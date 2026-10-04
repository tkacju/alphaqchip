import shutil
import subprocess
from pathlib import Path

import pytest
from pydantic import ValidationError

from alphaqchip.hpc.slurm import (
    ContainerSpec,
    EnvironmentSetup,
    SlurmJobSpec,
    render_sbatch,
    write_sbatch,
)


def _bash_syntax_ok(script: str, tmp_path: Path) -> None:
    if shutil.which("bash") is None:
        pytest.skip("bash not available")
    path = tmp_path / "job.sbatch"
    path.write_text(script)
    subprocess.run(["bash", "-n", str(path)], check=True)


def test_cpu_job(tmp_path: Path) -> None:
    script = render_sbatch(
        SlurmJobSpec(job_name="cpu", cpus_per_task=4, command=["alphaqchip demo"])
    )
    assert "#SBATCH --cpus-per-task=4" in script
    assert "--gpus" not in script
    assert ': "${ALPHAQCHIP_RESULTS:?' in script
    assert "set -euo pipefail" in script
    assert script.strip().endswith("alphaqchip demo")
    _bash_syntax_ok(script, tmp_path)


def test_single_gpu_job_without_assumed_model(tmp_path: Path) -> None:
    spec = SlurmJobSpec(
        job_name="gpu",
        gpus_per_node=1,
        mem="64G",
        time="24:00:00",
        env_vars={"NEQUIP_CONFIG": "$ALPHAQCHIP_DATA/x.yaml"},
        environment=EnvironmentSetup(
            modules=["cuda"], activate='source "$ALPHAQCHIP_VENV/bin/activate"'
        ),
        command=["nequip-train -cn x"],
    )
    script = render_sbatch(spec)
    assert "#SBATCH --gpus-per-node=1" in script
    assert "a100" not in script.lower() and "h100" not in script.lower()
    assert 'export NEQUIP_CONFIG="$ALPHAQCHIP_DATA/x.yaml"' in script
    assert "nvidia-smi" in script
    assert "module load cuda" in script
    _bash_syntax_ok(script, tmp_path)
    typed = render_sbatch(spec.model_copy(update={"gpu_type": "a100"}))
    assert "#SBATCH --gpus-per-node=a100:1" in typed


def test_multi_gpu_uses_srun_and_container(tmp_path: Path) -> None:
    spec = SlurmJobSpec(
        job_name="multi",
        gpus_per_node=4,
        ntasks_per_node=4,
        container=ContainerSpec(image="/images/aqc.sif", binds=["/scratch"]),
        command=["python train.py"],
    )
    script = render_sbatch(spec)
    assert "srun apptainer exec --nv --bind /scratch /images/aqc.sif python train.py" in script
    _bash_syntax_ok(script, tmp_path)


def test_array_job(tmp_path: Path) -> None:
    spec = SlurmJobSpec(
        job_name="arr",
        array="0-9%5",
        command=["alphaqchip search seed=$((1 + SLURM_ARRAY_TASK_ID))"],
    )
    script = render_sbatch(spec)
    assert "#SBATCH --array=0-9%5" in script
    assert "#SBATCH --output=%x-%A_%a.out" in script
    path = write_sbatch(spec, tmp_path / "a.sbatch")
    assert path.stat().st_mode & 0o100
    _bash_syntax_ok(script, tmp_path)


@pytest.mark.parametrize(
    ("field", "value"), [("mem", "lots"), ("time", "1 day"), ("array", "0-9%x")]
)
def test_invalid_specs(field: str, value: str) -> None:
    with pytest.raises(ValidationError):
        SlurmJobSpec(**{field: value, "command": ["true"]})
    with pytest.raises(ValidationError):
        SlurmJobSpec(gpu_type="a100", command=["true"])


def test_committed_examples_are_valid_bash(tmp_path: Path) -> None:
    repo = Path(__file__).resolve().parents[2]
    for script in sorted((repo / "slurm").glob("*.sh")):
        _bash_syntax_ok(script.read_text(), tmp_path)
