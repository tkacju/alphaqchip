# Layout agent: AlphaChip for qubit cells

The layout agent places the qubit cells of a design on the chip plane. It
learns with reinforcement learning on GPUs, following the method of
Mirhoseini et al., *Chip Placement with Deep Reinforcement Learning*
(arXiv:2004.10746; Nature 594, 207, 2021). The goal is to bring the design as
close to the surface-code threshold as the layout allows, at the smallest
area. Each layout goes back into the full AlphaQChip pipeline (toy or
circuit-level QEC) for verification.

It is decision level 5 (placement) of the hierarchical design agent
(`alphaqchip.agents`). The architecture search (NSGA-II / MOBO) chooses the
cell: platforms, roles, coupling and readout. The layout agent decides where
the cells go.

> **TOY / NOT EXPERIMENTAL DATA** while the designs are toy (all except
> `diamond/nv_literature`). The decoupling residual of the crosstalk model is a
> TOY constant (`layout.crosstalk_suppression`, default 1e-3).

## AlphaChip, mapped to quantum processors

| AlphaChip (chip placement) | layout agent (qubit cells) |
|---|---|
| netlist: macros, standard cells, nets | rotated surface-code patch of distance d: 2d² − 1 cells (d² data, d² − 1 measure), one edge per CNOT of the syndrome schedule. Positions and couplings equal Stim's `rotated_memory_z` up to a symmetry of the square (tested) |
| canvas, grid of up to 128 × 128 | chip plane, G × G grid whose cell resolves the minimum spacing (default 4 cells per minimum spacing = 1/8 of the design pitch); side 1.6 × the regular patch; G ≤ 128 |
| macros placed one at a time (by size, topological order) | cells placed one at a time in breadth-first order over the couplings from the patch centre, so every cell follows one of its partners; the first goes to the centre |
| density and overlap masks | minimum-spacing mask, plus a reach mask: within 3 design pitches of a placed partner |
| reward −(wirelength + λ congestion), at the end of the episode | −cost at the end, relative to the regular lattice: cost = log10(p_eff / p_th) + 0.1 (area − 1), from a physics proxy of couplings, crosstalk, decoherence and the design's surface-code law |
| Edge-GNN encoder (Eq. 5), graph embedding = mean of edge embeddings | the same Edge-GNN, with physics features (below) |
| policy: deconvolutions to a 128 × 128 map; value: MLP | fully convolutional decoder over physics feature maps, conditioned on the graph, current-cell and metadata embeddings (FiLM), masked logits; value: MLP |
| supervised pre-training on 10,000 placements (reward prediction) | `alphaqchip layout pretrain`: random, lattice and annealed placements of the training designs and randomised variants |
| PPO; zero-shot and fine-tuned on unseen netlists | `alphaqchip layout train` (PPO); zero-shot on larger codes, other field directions, unseen designs; optional fine-tuning |
| final evaluation with commercial EDA tools | `alphaqchip layout verify`: the full pipeline with the layout's coupling, crosstalk and pitch |
| baselines: simulated annealing, RePlAce, human experts | regular lattice (the textbook layout), best affine lattice (tuned by search), greedy, simulated annealing, random |

## Physics proxy (`layout/proxy.py`)

The proxy turns a batch of placements into the pipeline's error rates on CPU,
Apple GPU (MPS) or CUDA. It uses the same formulas as the pipeline:

- **Intended couplings** (the CNOT pairs): dipolar
  J = D (1 − 3 cos² θ) / r³, with θ the angle between the pair and the
  magnetic field; exchange J = J_ref exp(−(r − r_ref)/λ), with λ = 0.1 nm
  (TOY default; through-bond decay lengths are about 1–5 Å). With exponential
  exchange, molecular designs gain steeply from packing to the minimum
  spacing, so set `min_spacing` to the molecule's real size. D is anchored so that
  the regular layout reproduces the design's evaluated link strength. A
  measured strength therefore wins over the point-dipole value: for
  `nv_literature` it is 4.93 kHz at 25 nm (Dolde 2013).
- **Gate time and error.** The CZ time is 1/(2|J|). The link-gate error is
  composed from the decoherence of both spins during the gate, the control
  error and the gate's declared drive crosstalk. The rest of the cell's
  two-qubit sequence (e.g. electron-nuclear transfers) and of its round come
  from the evaluation.
- **Round time.** The rest of the round plus four CNOT layers. The layers are
  synchronous, so the slowest coupling sets each layer. The data carrier
  (e.g. a nuclear memory) idles for the round.
- **Crosstalk.** Every unintended pair keeps its always-on ZZ coupling for the
  round. Dynamical decoupling leaves a fraction s (TOY, 1e-3) of the
  conditional phase φ = 2π |J| t_round s, giving an error sin²(φ/2) per pair,
  combined per cell. It enters where the pipeline puts `noise.p_crosstalk`: in
  the two-qubit error for the toy law, on the data like idling for the
  circuit-level law.
- **Collapse and law.** The errors collapse to the toy p_eff with the
  pipeline's weights. The margin log10(p_eff/p_th) uses the design's
  surface-code law: the circuit-level calibration (`docs/qec.md`) when the
  evaluation ran with `physics=circuit`, else the toy law (1 %).
- **Area.** The bounding box of the cell centres plus one pitch, relative to
  the regular layout.

**Validation.** On the regular lattice, with crosstalk off, the proxy matches
the pipeline. For `nv_literature`, p_eff agrees to 0.3 % and the coupling is
exact. For the toy seeds, p_eff agrees to 0–6 % and p_2q to 5–11 %. The
residual is the difference between the median of a Monte Carlo composition
and the composition of medians, for inputs with spreads of up to ×3.

## Environment (`layout/env.py`)

B episodes run in parallel as tensors on one device. The policy sees:

- **Feature maps** of the canvas: occupancy; data-cell occupancy; the mask;
  the weakest coupling to the placed partners of the current cell (gate
  speed) if it were placed at each grid cell; the coupling load from placed
  non-partners (crosstalk); the fraction of placed partners within reach; and
  x/y coordinates.
- **The netlist graph.** Node features: kind, placed, current, position,
  partner progress, weakest partner coupling, crosstalk load. Edge features:
  both ends placed, coupling, cos² of the angle to the field, distance.
- **Metadata**: field direction, coherence times in units of the coupling,
  error rates, decoupling residual, minimum spacing, coupling law, crosstalk
  channel, threshold, code distance, canvas resolution.

Coupling and mask kernels are precomputed once per netlist on the device and
gathered per step. A step costs O(B G²) plus the network.

## Network (`layout/model.py`)

- **Edge-GNN** (paper Eq. 5), three layers:
  e_ij = fc_e(concat(fc_v(v_i), fc_v(v_j), w_ij)), then v_i = mean_j e_ij,
  with a residual connection and layer norm. The graph embedding is the mean
  edge embedding. Hidden size 32, as in the paper.
- **Context**: [graph embedding, embedding of the cell being placed,
  metadata MLP].
- **Policy.** A full-resolution stem; a residual trunk at half resolution
  with dilated convolutions (dilation 1, 2, 4, 8), FiLM-conditioned on the
  context; then fusion with the stem, logits per grid cell and masking.
- **Coupling prior.** A learnable 1 × 1 skip from the maps to the logits,
  started with weight 4 on the weakest-partner-coupling map
  (`layout.model.coupling_prior`; 0 turns it off). In a probe on the SiC demo
  netlist (64 episodes per iteration, 40 iterations), the greedy policy
  reached cost 1.16 with the prior and 1.75 without it (regular lattice 1.53).
  The `greedy` baseline is this prior alone, so the report shows what
  learning adds.
- **Value**: MLP on the context and pooled trunk features.

The model has about 94,000 parameters and works for any canvas size and code
distance.

## Training (`layout/train.py`)

- **PPO.** Each iteration takes one training netlist (round robin), runs
  `ppo.envs` placements and rewards each at the end with
  cost(regular) − cost. GAE uses λ = 0.95 with no discounting. The clipped
  surrogate uses 0.2; entropy bonus 0.01 → 0.001; value coefficient 0.5;
  gradient clip 0.5; Adam with learning rate 3e-4; 4 epochs × 4 minibatches.
  Updates replay the deterministic episodes instead of storing observations,
  and evaluate up to `ppo.max_forward_batch` (episode, step) samples per pass.
- **Domain randomisation** (`ppo.randomize_physics`): field direction,
  coherence versus coupling, error rates and the decoupling residual, within
  an order of magnitude.
- **Checkpoints**: policy, optimiser, iteration, best layouts and random
  states, written atomically to `$ALPHAQCHIP_SCRATCH/layout/<name>/latest.pt`.
  `layout.resume=auto` continues; `ppo.iterations` is the total. SIGTERM,
  SIGUSR1 and SIGINT stop after the current iteration with a checkpoint
  (exit code 4).
- **Pre-training** (`layout pretrain`). A reward model with the policy's
  encoder learns the standardised proxy terms (cost, margin, crosstalk,
  round time, area) of complete placements: random sequential, jittered
  affine lattices and annealed. The encoder then initialises the policy
  (`layout.encoder=...`).

## Baselines (`layout/baselines.py`)

All methods use the agent's canvas, so they compete on the same design space.

| method | what |
|---|---|
| regular | the textbook rotated-surface-code lattice at the design's pitch |
| lattice | the best affine lattice (scale, rotation, aspect, shear): random search with zooming refinement, rescaled to the minimum spacing; what a designer would tune |
| greedy | each cell at the cell of strongest weakest-partner coupling, less a small crosstalk penalty (the agent's prior alone) |
| anneal | simulated annealing from random placements: Gaussian moves, jumps next to a coupling partner, swaps; Metropolis acceptance; 32 chains × 10,000 steps |
| lattice + anneal | the same annealing, started from the best lattice |
| random | uniformly random valid sequential placements (best of 64) |

## Verification (`layout/verify.py`)

The pipeline has one inter-cell coupling per design and a declared crosstalk.
A layout changes three inputs:

- **The link coupling**, scaled to the *slowest* intended coupling. It sets
  the synchronous round; the pipeline then charges every link gate that
  duration, which is conservative.
- **`error_budget.crosstalk`**: the layout's crosstalk.
- **The cell pitch**, scaled by √(area ratio).

The original and the laid-out design are evaluated by the same pipeline on
common random numbers (`Pipeline.evaluate(common_random_numbers=...)`), so the
difference is the layout's effect, not Monte Carlo noise. With crosstalk off,
the regular layout reproduces the design's p_eff, round time and coupling to
10⁻⁴ (tested). With `physics=circuit` the verification re-calibrates the
surface-code law on the layout's noise mix.

## Commands

```bash
pip install -e ".[layout]"                              # PyTorch + matplotlib
alphaqchip layout baselines layout=anisotropic_sic      # baselines only (seconds)
alphaqchip layout pretrain  layout=default              # encoder pre-training
alphaqchip layout train     layout=anisotropic_sic      # PPO, evaluation, verification
alphaqchip layout train     layout=default layout.device=mps layout.encoder=<encoder.pt>
alphaqchip layout evaluate  layout=default layout.policy=<run dir or checkpoint> physics=circuit
alphaqchip layout verify    layout=default layout.layout_file=<run dir>/layouts/<netlist>/<method>.json
make layout-smoke                                       # every stage in about a minute (CPU)
```

`layout.device` is `auto` (CUDA, then MPS, then CPU), `cpu`, `cuda`,
`cuda:1` or `mps`.

**From architecture search to layout.** `layout.search_run=<search run
directory>` adds the `layout.search_top` (default 5) distinct designs of an
architecture search that are nearest to threshold and have a near-field link.
Each design is rebuilt exactly from its genome with the run's search space and
temperature (the physics hash matches the search's, tested). They are test
netlists: zero-shot for a trained policy, against the baselines, and verified
by the pipeline. With `layout.search_train=true` they are also trained on. The
workflow is search (CPU array) → layout (GPU) → verification:

```bash
alphaqchip search search=toy_heterogeneous physics=circuit search.workers=8
alphaqchip layout train layout=default physics=circuit \
    layout.search_run=results/runs/<...-search-...> layout.search_train=true
```

| configuration | designs | use |
|---|---|---|
| `smoke` | SiC V_Si with an in-plane field, d = 3 | tests and the cluster smoke job |
| `anisotropic_sic` | SiC V_Si with in-plane fields at 0° and 45°; zero-shot d = 5 and a field at 30° | laptop demo (about 31 min on an Apple GPU) |
| `default` | SiC, NV (literature and toy), molecular spin, the heterogeneous role-library example; declared and in-plane fields; zero-shot d = 5, other fields, fullerene | one policy for the seed library |
| `cluster` | `default` with d = 3 and 5 in training, 256 episodes per iteration, 4,000 iterations, zero-shot d = 7 | GPU cluster (`docs/hpc.md`) |

Designs are `{architecture, overrides, field_direction, temperature,
min_spacing, label}`. The overrides are builder overrides, as in a search
genome, e.g. `{"interface.distance": "2 nm"}`. `min_spacing` is the closest
allowed distance between cells, e.g. `"1.0 nm"` for C60: the fcc C60
nearest-neighbour distance is a/√2 = 1.00 nm with a = 14.17 Å (Heiney et al.,
PRL 66, 2911, 1991). Without it, `layout.min_spacing_fraction` (0.5) times
the design pitch applies. Photonic and transmon designs have no
near-field spin link and cannot be laid out.

Outputs (run directory): `report.md`, `results.json`,
`layouts/<netlist>/<method>.json` (positions in metres, metrics, physics),
`plots/<netlist>.png`, `metrics.jsonl`, `checkpoints/policy.pt` or
`encoder.pt`, and `run_record.json`.

## Results (local demo, 2026-10-06)

`alphaqchip layout train layout=anisotropic_sic` on an Apple M-series GPU
(MPS): 240 PPO iterations × 64 episodes in 29 min, evaluation and
verification in 2 min. One policy, trained at d = 3 on two in-plane field
directions (0° and 45°, plus 20 % randomised physics). Cells are SiC V_Si
(TOY seed), with a minimum spacing of half the 10 nm design pitch. Cost is
log10(p_eff/p_th) + 0.1 (area − 1), so lower is better.

| netlist | regular lattice | best affine lattice | annealing | greedy prior | agent (greedy) | agent (best of 64 / + polish) |
|---|---|---|---|---|---|---|
| B in plane, d = 3 (trained) | 1.547 | 1.031 | 1.074 | 1.356 | 1.032 | 1.031 |
| B in plane, d = 5 (zero-shot) | 1.547 | 1.037 | 1.775 | 1.425 | 1.040 | 1.038 |
| B at 30°, d = 3 (zero-shot) | 1.417 | 1.036 | 1.149 | 1.330 | 1.070 | 1.065 |
| B at 30°, d = 5 (zero-shot) | 1.417 | 1.036 | 1.801 | 1.521 | 1.089 | 1.071 |

The full pipeline (toy law), with each layout's coupling, crosstalk and pitch,
on common random numbers. Values are p_eff / threshold; lower is closer to
threshold:

| netlist | design as declared (field ⊥ chip) | regular lattice | best affine lattice | agent |
|---|---|---|---|---|
| B in plane, d = 3 | 26.1 | 35.2 | 13.1 | 13.1 |
| B in plane, d = 5 | 26.1 | 35.2 | 13.1 | 13.1 |
| B at 30°, d = 3 | 26.1 | 28.9 | 13.1 | 14.1 |
| B at 30°, d = 5 | 26.1 | 28.9 | 13.1 | 14.1 |

- **What the layout does.** With the field in the chip plane, the textbook
  lattice puts every CNOT pair at 45° to B, which halves the coupling. The
  agent and the lattice search both find dense rotated/sheared lattices at
  the minimum spacing, with every pair near the field axis. The slowest
  coupling is 8× the design's. That cuts the round time 5–10× and brings the
  design 2.7× closer to threshold than the regular lattice. It is still 13×
  above: the layout cannot fix the SiC cell's other errors.
- **Agent versus baselines.** On the trained netlist the agent equals the
  tuned affine lattice and beats annealing. Zero-shot on 49 cells it stays
  within 0.2 % of the lattice, while annealing from random placements with
  the same budget does not converge (1.78). With an unseen field direction it
  is 3 % worse in cost (14.1× against 13.1× above threshold). Here the
  4-parameter lattice search is a very strong baseline, because the optimum
  is a lattice. The agent's value is that it learns such structure without
  being told, and transfers it.
- **Generalisation needs varied training.** A first run (one field
  direction, 150 iterations, no randomisation) failed zero-shot when both the
  field and the code size changed (1.41, no better than the regular lattice).
  Two field directions plus randomisation fixed that (1.07).
- **What the reward does not see.** The denser layout lowers the pipeline's
  addressing margin from 0.040 to 0.016, where 1 or more passes. SiC fails
  optical addressing even at its design pitch, and the toy cost per logical
  qubit rises by 11 %. See the limitations below.

These numbers are TOY. They show that the machinery works and what the layout
lever is worth for this cell, not what a real SiC chip achieves.

## Limitations

- **Couplings.** Point dipoles and an exponential exchange law. No orbital
  structure, strain or spin-orbit anisotropy; g is isotropic.
- **Crosstalk.** Static ZZ with a scalar decoupling residual (TOY). No
  drive crosstalk from neighbouring control fields beyond the gate's declared
  value, no frequency crowding or addressability, no readout-induced
  dephasing of neighbours. NV centres 10–25 nm apart cannot be read out
  optically one by one without super-resolution methods; the readout
  geometry is not modelled.
- **Deterministic placement is assumed.** This is the largest blind spot.
  Layouts at 5–10 nm spacing assume every defect or molecule sits exactly at
  its site. Today's implantation straggle and self-assembly disorder are of
  the same order, and `placement_precision` and placement yield (which the
  pipeline uses for cost) do not enter the layout yet. A layout that needs
  nanometre precision is a target for fabrication, not a buildable design.
- **What is not placed.** Control wiring, electrodes and optical access are
  not placed, and there is no wiring congestion term (AlphaChip's second
  reward term). The verification reports the pipeline's scale-level
  addressing margin (spectral slots per optically resolvable spot) and wiring
  margin. A denser layout that gains in p_eff but fails addressing is visible
  there, not in the reward.
- **Scope.** One surface-code memory patch: no lattice-surgery seams between
  patches, no magic-state factories. The cells of heterogeneous designs are
  placed whole; their internal interface sites are part of the cell's error
  rates.
- **Pipeline coupling.** The pipeline uses one coupling per design;
  verification takes the slowest, which is conservative.
- **Surface-code law.** It is the design's own, fixed during training. The
  layout changes the noise mix, which only the verification re-calibrates.
- **Canvas.** Grid quantisation is 1/8 of the pitch. The canvas is fixed at
  1.6 × the regular patch (`layout.canvas.canvas_factor`).

## Next

- Frequency crowding and addressability, and control or readout access, in
  the reward (AlphaChip's congestion analogue).
- Placement errors from fabrication, as a robustness term or randomisation.
- Several logical patches with lattice-surgery seams; magic-state factories.
- Interface sites of heterogeneous cells as separate nodes.
- Co-design: the layout agent inside the architecture search, so the
  pipeline sees each design at its best layout.
