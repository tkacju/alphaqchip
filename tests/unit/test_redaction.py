"""Credentials never reach error output, tracebacks or run records."""

from alphaqchip.core.redaction import is_secret_name, redact, redact_environment

FAKE_KEY = "FAKEKEY0123456789abcdef"


def test_secret_names() -> None:
    assert all(
        is_secret_name(n) for n in ("MP_API_KEY", "X-API-KEY", "GITHUB_TOKEN", "DB_PASSWORD")
    )
    assert not any(is_secret_name(n) for n in ("ALPHAQCHIP_RESULTS", "HOME", "SLURM_JOB_ID"))


def test_redact_covers_raw_stripped_and_repr_forms() -> None:
    message = f"Invalid header value {(FAKE_KEY + chr(10)).encode()!r}"  # as http.client prints it
    out = redact(message, [("MP_API_KEY", FAKE_KEY + "\n")])
    assert FAKE_KEY not in out and out == "Invalid header value b'<MP_API_KEY redacted>'"
    assert (
        redact(f"key={FAKE_KEY}", [("MP_API_KEY", f"  {FAKE_KEY}  ")])
        == "key=<MP_API_KEY redacted>"
    )


def test_redact_environment_only_touches_secret_variables() -> None:
    env = {"MP_API_KEY": FAKE_KEY, "ALPHAQCHIP_RESULTS": "/scratch/results", "SOME_TOKEN": "1"}
    out = redact_environment(f"{FAKE_KEY} in /scratch/results, flag 1", env)
    assert out == "<MP_API_KEY redacted> in /scratch/results, flag 1"  # short values kept
