# MD / UMA Batch Workflow

This workflow starts long-running UMA/fairchem bulk MD calculations after a supercell seed has been built and visually validated. It is intended for workstation/GPU execution, not the local lightweight agent runtime.

## UMA checkpoint requirement

UMA/fairchem model weights are not bundled with this repository. The user must provide a checkpoint on the machine that will run MD.

Recommended local path inside a clone/worktree:

```bash
state/models/uma/uma-s-1p2.pt
```

This repository includes the empty placeholder directory `state/models/uma/`. The user should place or symlink the UMA checkpoint there, using the filename `uma-s-1p2.pt` unless the run card specifies a different checkpoint name.

`state/` remains ignored for runtime/model content, so this path is safe for large or licensed model files. If the user keeps the checkpoint elsewhere, the run card must set `model.uma_checkpoint` to that absolute path. Before any MD launch, the agent must verify the path on the target machine with `test -f "$KIM_UMA_CKPT"` or equivalent and stop if it is missing.

Do not download, copy, or commit UMA weights unless the user explicitly provides a permitted source and approves the action. Never add model checkpoints to git.

## Remote checkout requirement

A workstation name such as `GPU2` identifies only the machine. It does **not** identify a valid ASDKit deployment checkout.

Before launching any GPU job, the agent must either:

1. create a fresh remote clone/worktree from `origin/main`; or
2. verify an existing remote checkout is clean, on `main`, up to date with origin, and contains required modules such as `asdkit/surfaces/thermostat.py`.

Recommended remote checkout path:

```text
/home/<user>/MANIAC-gpu
```

Safe remote bootstrap pattern:

```bash
ssh <host> 'bash -lc '\''
set -euo pipefail
cd /home/<user>
if [ ! -d MANIAC-gpu/.git ]; then
  git clone https://github.com/nikitakavka/MANIAC.git MANIAC-gpu
fi
cd MANIAC-gpu
git fetch origin
git checkout main
git pull --ff-only
mkdir -p state/models/uma
uv run python - <<"PY"
import asdkit.surfaces.thermostat
print("remote ASDKit deployment checkout OK")
PY
'\'''
```

If an existing remote checkout is on another branch, missing `asdkit/surfaces/thermostat.py`, dirty, or used by running jobs, stop and ask the user whether to create a separate deployment checkout.

## Missing-context stop checklist

Before any remote/long MD action, stop and ask if any of these are unknown:

- target workstation, cluster, or SSH alias;
- username, if not encoded in an SSH alias;
- remote deployment checkout path, or permission to create `/home/<user>/MANIAC-gpu`;
- UMA/fairchem checkpoint path on the target machine;
- whether the checkpoint should be copied, symlinked, or already exists;
- CUDA device / GPU allocation;
- scheduler vs `nohup` launch policy;
- run label/output directory;
- number of trajectories and nonzero phase lengths;
- permission to start background jobs.

The correct response to missing context is a short question or checklist, not a best guess. Do not search broadly through unrelated remote directories to fill gaps.

## Launch-control rule for amorphous generation

When a user asks to **generate** or **amorphize** a surface, the agent must not run the zero-step defaults. First propose an editable Kim/reference run card in chat and wait for explicit approval. `max_md_steps_per_phase=0` or all-zero phase steps mean **dry-run/static manifest only**, not surface generation.

Minimum information to show before launch:

- material and seed path;
- composition and density;
- number of trajectories/bulks;
- pre-melt, melt, and quench temperatures with nonzero steps/ps;
- timestep, Langevin tau/friction, UMA checkpoint path/backend, write interval;
- output directory/run id;
- any deviation from Kim/reference settings.

Reference settings to propose unless the user gives alternatives:

| Material | Seed/composition | Density | Pre-melt | Melt | Quench | Notes |
|---|---|---:|---|---|---|---|
| SiO2 | alpha-quartz COD 1011172, 3x3x2, Si54O108 | 2.2 g/cm3 | 6000 K | 3000 K | 3000 -> 300 K | prompt user to choose feasible 3/5/5 ps profile vs longer Kim-like 10/15 ps melt/quench budget |
| SiON / SiNx:O | beta-Si3N4/O-substituted seed, Si72N80O8 | 2.6 g/cm3 | 5000 K | 4000 K | 4000 -> 300 K | remove evolved isolated N2-like molecules before slab work if detected |

Default nonzero proposal for the workstation profile is `1 fs` timestep with `3000` pre-melt steps, `5000` melt steps, and `5000` quench steps (`3/5/5 ps`). Also offer the longer Kim-like budget (`10 ps` melt and `15 ps` quench, plus a user-approved pre-melt) when GPU time allows. Use `tau=1000 fs` as the corrected default; offer `500 fs` only as an explicitly stronger-coupled option. If a command would use zero MD steps while the user intends generation, stop and ask for nonzero phase settings.

## Human input accepted

The user may provide either natural language or a parameter card. The agent must normalize the request into an interpreted run card and ask one confirmation before launching remote jobs.

Example natural-language request:

```text
Start the SiO2 and SiON UMA bulk batches on our GPU workstations. Use the COD alpha-quartz SiO2 seed with 14 trajectories and the SiON beta-Si3N4/O-substituted seed with 8 trajectories. Use UMA uma-s-1p2.pt, fairchem-core 2.21, timestep 1 fs, and stronger thermostat tau 1000 fs for the restart.
```

Interpreted run card shape:

```yaml
run_family: "uma_bulk_md"
launch_mode: "ssh_workstation"     # ssh_workstation | local | queue
workstations:
  sio2:
    host: null                       # ask user if missing
    user: null                       # ask user if missing or infer from ssh alias only if clear
    repo_path: "/home/<user>/MANIAC-gpu"
    cuda_visible_devices: null       # optional; set if needed
  sion:
    host: null
    user: null
    repo_path: "/home/<user>/MANIAC-gpu"
    cuda_visible_devices: "0"
ssh:
  key_path: null                     # agent may inspect ~/.ssh filenames, never print private key contents
  ssh_alias: null                    # optional ~/.ssh/config alias
model:
  uma_checkpoint: "state/models/uma/uma-s-1p2.pt"  # ask user to place/symlink this or provide an absolute path
  fairchem_core: "2.21.0"
  numpy_constraint: "numpy<2.5"
  ase: ">=3.29.0"
  pydantic: ">=2.13.4"
shared_md:
  ensemble: "Langevin NVT-style custom integrator"
  timestep_fs: 1.0
  tau_fs: 1000                       # corrected default; 500 for stronger coupling if approved
  friction_gamma_fs_inv: 0.001       # 1/tau
  global_rng_seed: 20260702
  trajectory_seed_formula: "9300+i"
  write_velocities: true             # required for patched/restartable scripts if available
runs:
  sio2:
    enabled: true
    run_id_prefix: "asdkit_sio2_bulk_14traj_premelt3ps"
    seed_path: "data/processed/kim_alpha_quartz_seed/kim_sio2_alpha_quartz_cod1011172_3x3x2_density2p2.extxyz"
    composition: "Si54O108"
    density_g_cm3: 2.2
    n_traj: 14
    write_interval_steps: 5
    phases:
      pre_melt: {steps: 3000, T_K: 6000}
      melt: {steps: 5000, T_K: 3000}
      quench: {steps: 5000, T_start_K: 3000, T_end_K: 300}
    concern: "current 6000K/3ps weak-coupled runs may not amorphize SiO2 strongly"
  sion:
    enabled: true
    run_id_prefix: "asdkit_sion_bulk_8traj_premelt3ps"
    seed_path: "data/processed/kim_beta_si3n4_sion_seed/kim_sion_beta_si3n4_cod1001244_2x2x3_Si72N80O8_density2p6.extxyz"
    composition: "Si72N80O8"
    density_g_cm3: 2.6
    n_traj: 8
    write_interval_steps: 1
    phases:
      pre_melt: {steps: 3000, T_K: 5000}
      melt: {steps: 5000, T_K: 4000}
      quench: {steps: 5000, T_start_K: 4000, T_end_K: 300}
```

## Shared MD setup

| Parameter | Default / current value |
|---|---|
| Potential/model | User-provided UMA checkpoint, default path `state/models/uma/uma-s-1p2.pt`, via `fairchem-core==2.21.0` |
| Ensemble/thermostat | Langevin NVT-style custom integrator |
| MD timestep | `1 fs` for bulk Si/O/N systems with no H terminations |
| Friction timescale τ | current jobs used `5000 fs = 5 ps`; corrected restart default should be `1000 fs`, or `500 fs` for stronger coupling if approved |
| Friction constant γ | `1/τ`; for τ=5000 fs, γ=`0.0002 fs⁻¹`; for τ=1000 fs, γ=`0.001 fs⁻¹`; for τ=500 fs, γ=`0.002 fs⁻¹` |
| Random seed | global RNG `20260702`; trajectory seeds `9300+i` |
| Velocity/restart state | current jobs did not write velocities; future patched scripts should write velocities/restart state |

## Current/reference run profiles

### SiO2 bulk profile

| Field | Value |
|---|---|
| Trajectories | 14 |
| Seed | α-quartz COD 1011172, 3×3×2 |
| Composition | Si54O108, 162 atoms |
| Density | 2.2 g/cm³ |
| Cell lengths | 15.68 × 15.68 × 11.50 Å, angles 90,90,120° |
| Write interval | every 5 MD steps = every 5 fs |

Phases:

```text
pre-melt: 3000 steps = 3 ps @ 6000 K
melt:     5000 steps = 5 ps @ 3000 K
quench:   5000 steps = 5 ps, linear 3000 → 300 K
total:    13000 steps = 13 ps
```

Current observed issue: SiO2 may not be amorphizing strongly enough. Before launching a restarted/patched production run, the agent should propose one of these options and ask for approval:

1. **Thermostat correction first:** keep temperatures/phases but set `KIM_TAU_FS=1000` or stronger `500`.
2. **Stronger SiO2 premelt:** increase pre-melt duration and/or temperature only if the user agrees, e.g. 6000 K for longer than 3 ps or a higher-temperature premelt. Flag this as a deviation from the current reference profile.
3. **Run both control and stronger profile:** one reference-like run plus one stronger-amorphization run, if GPU budget permits.

### SiON / SiNx:O bulk profile

| Field | Value |
|---|---|
| Trajectories | 8 |
| Seed | β-Si3N4 COD 1001244, 2×2×3, O-substituted |
| Composition | Si72N80O8, 160 atoms |
| Density | 2.6 g/cm³ |
| Cell lengths | 16.14 × 16.14 × 9.26 Å, angles 90,90,120° |
| Write interval | every 1 MD step = every 1 fs |

Phases:

```text
pre-melt: 3000 steps = 3 ps @ 5000 K
melt:     5000 steps = 5 ps @ 4000 K
quench:   5000 steps = 5 ps, linear 4000 → 300 K
total:    13000 steps = 13 ps
```

Current assessment: SiON/SiNx:O appears acceptable relative to SiO2; keep profile unless diagnostics show otherwise.

## Workstation / SSH launch policy

The agent should not assume where to launch GPU jobs. It should ask for or confirm:

- workstation host, cluster name, or SSH alias;
- username if not encoded in SSH alias;
- clean remote deployment checkout path;
- UMA/fairchem checkpoint path;
- GPU/CUDA device policy;
- SSH key path or SSH config alias;
- whether a queue system exists or jobs should use `nohup`.

Safe SSH-key behavior:

- The agent may list likely key filenames in `~/.ssh` and inspect `~/.ssh/config` host aliases.
- Never print, copy, or commit private-key contents.
- Prefer user-confirmed SSH alias from `~/.ssh/config`.
- If no key/alias is found, ask the user which key or host to use.

Queue detection after SSH access is confirmed:

```bash
command -v sbatch || command -v qsub || command -v bsub || true
nvidia-smi || true
pwd
```

If `sbatch`, `qsub`, or `bsub` exists, adapt the launch to the queue system and show the generated job script before submission. If no queue is present, use the `nohup` template below.

## No-queue `nohup` launch templates

These are templates. The agent must fill host/user/repo path/script path from the interpreted card and confirm with the user before launch.

### SiO2 batch

```bash
cd /home/<user>/MANIAC-gpu

export PYTHONPATH=$PWD
export RUN_ID=asdkit_sio2_bulk_14traj_premelt3ps_$(date +%Y%m%d_%H%M%S)
export KIM_BATCH_OUT=data/processed/$RUN_ID
export KIM_SEED_PATH=data/processed/kim_alpha_quartz_seed/kim_sio2_alpha_quartz_cod1011172_3x3x2_density2p2.extxyz
export KIM_N_TRAJ=14
export KIM_WRITE_INTERVAL=5
export KIM_TIMESTEP_FS=1.0
export KIM_TAU_FS=1000
export KIM_UMA_CKPT=state/models/uma/uma-s-1p2.pt
export ASDKIT_UMA_DEVICE=cuda
# Optional if multiple GPUs are visible:
# export CUDA_VISIBLE_DEVICES=0

mkdir -p "$KIM_BATCH_OUT" logs

nohup /home/<user>/.local/bin/uv run --no-project --python 3.12 \
  --with "numpy<2.5" \
  --with "fairchem-core==2.21.0" \
  --with "ase>=3.29.0" \
  --with "pydantic>=2.13.4" \
  python /tmp/asdkit_uma_seed_batched_sio2.py \
  > logs/${RUN_ID}.log 2>&1 &

pid=$!
echo $pid > logs/${RUN_ID}.pid

echo "$RUN_ID"
echo "$KIM_BATCH_OUT"
echo "logs/${RUN_ID}.log"
echo "logs/${RUN_ID}.pid"
```

### SiON batch

```bash
cd /home/<user>/MANIAC-gpu

export PYTHONPATH=$PWD
export RUN_ID=asdkit_sion_bulk_8traj_premelt3ps_$(date +%Y%m%d_%H%M%S)
export KIM_BATCH_OUT=data/processed/$RUN_ID
export KIM_SEED_PATH=data/processed/kim_beta_si3n4_sion_seed/kim_sion_beta_si3n4_cod1001244_2x2x3_Si72N80O8_density2p6.extxyz
export KIM_N_TRAJ=8
export KIM_WRITE_INTERVAL=1
export KIM_TIMESTEP_FS=1.0
export KIM_TAU_FS=1000
export KIM_UMA_CKPT=state/models/uma/uma-s-1p2.pt
export CUDA_VISIBLE_DEVICES=0
export ASDKIT_UMA_DEVICE=cuda

mkdir -p "$KIM_BATCH_OUT" logs

nohup /home/<user>/.local/bin/uv run --no-project --python 3.12 \
  --with "numpy<2.5" \
  --with "fairchem-core==2.21.0" \
  --with "ase>=3.29.0" \
  --with "pydantic>=2.13.4" \
  python /tmp/asdkit_uma_seed_batched_sion.py \
  > logs/${RUN_ID}.log 2>&1 &

pid=$!
echo $pid > logs/${RUN_ID}.pid

echo "$RUN_ID"
echo "$KIM_BATCH_OUT"
echo "logs/${RUN_ID}.log"
echo "logs/${RUN_ID}.pid"
```

## Prelaunch checks

Run these on the workstation before launching:

```bash
cd <repo_path>
test -f "$KIM_UMA_CKPT" || echo "missing UMA checkpoint: $KIM_UMA_CKPT"
test -f "$KIM_SEED_PATH" || echo "missing seed: $KIM_SEED_PATH"
/home/<user>/.local/bin/uv --version
nvidia-smi || true
```

If the batch driver script lives in `/tmp`, check it exists and ask the user before replacing it:

```bash
test -f /tmp/asdkit_uma_seed_batched_sio2.py && head -20 /tmp/asdkit_uma_seed_batched_sio2.py
```

## Launch handoff

After launch, report:

```text
MD batch launched.

Workstation:
- host/user:
- repo path:
- queue/nohup:
- GPU/CUDA device:

Run:
- run id:
- output dir:
- log path:
- pid file or queue job id:
- seed path:
- n trajectories:
- phases:
- timestep:
- tau/friction:
- write interval:
- UMA checkpoint:

Caveats:
- velocity/restart logging status:
- deviations from reference profile:
- SiO2 amorphization concern/profile choice:

Monitor:
- tail command:
- status command:
```

## Monitoring commands

After informing the user that a job has launched, ask:

```text
Do you want me to give periodic calculation updates? If yes, tell me the update interval and total timeout. Defaults: every 5 minutes for 1 hour.
```

If the user agrees, the agent may run a bounded monitoring loop. The loop must have a timeout; do not monitor forever. Each update should summarize:

- run ID and host;
- alive/running status from PID or queue;
- current phase (`pre-melt`, `melt`, `quench`, etc.);
- current phase progress, e.g. `1760 / 5000 steps = 1.760 / 5.000 ps`;
- total progress, e.g. `4760 / 13000 steps = 4.760 / 13.000 ps = 36.6%`;
- estimated wall-clock step time from log/output timestamps if possible;
- ETA for current phase and total run;
- latest-frame geometry sanity from `scripts/eval_structure_sanity.py` when trajectory files exist;
- latest-frame amorphization/topology interpretation from `scripts/eval_amorphization.py` when `initial_seed_normalized.extxyz` exists;
- last warning/error lines from the log;
- most recent output files.

### No-queue one-shot status

```bash
cd <repo_path>
cat logs/<RUN_ID>.pid
ps -p $(cat logs/<RUN_ID>.pid) -o pid,etime,cmd
tail -n 80 logs/<RUN_ID>.log
find data/processed/<RUN_ID> -maxdepth 2 -type f | sort | tail -40
```

### Queue one-shot status

```bash
squeue -u $USER
qstat -u $USER
bjobs
tail -n 80 logs/<RUN_ID>.log
```

### Bounded no-queue update loop

Use this pattern locally on the workstation or through `ssh <host> 'bash -lc ...'`. Fill in `INTERVAL_S` and `TIMEOUT_S` from the user's preference.

```bash
cd <repo_path>
RUN_ID=<RUN_ID>
INTERVAL_S=300
TIMEOUT_S=3600
START=$(date +%s)
while true; do
  NOW=$(date +%s)
  if [ $((NOW - START)) -ge "$TIMEOUT_S" ]; then
    echo "monitor timeout reached after ${TIMEOUT_S}s"
    break
  fi
  echo "===== $(date -Is) $RUN_ID ====="
  if [ -f "logs/${RUN_ID}.pid" ]; then
    PID=$(cat "logs/${RUN_ID}.pid")
    ps -p "$PID" -o pid,etime,cmd || echo "PID $PID not running"
  fi
  tail -n 120 "logs/${RUN_ID}.log" | grep -Ei "phase|step|total|error|warning|traceback|nan|explod|finished|complete" | tail -n 40 || true
  find "data/processed/${RUN_ID}" -maxdepth 2 -type f -printf '%TY-%Tm-%Td %TH:%TM %.0s %p\n' 2>/dev/null | sort | tail -20 || true
  sleep "$INTERVAL_S"
done
```

### Fast sanity and amorphization evaluators

Two lightweight scripts are available for status updates and early failure detection. They read only the latest frame of each `traj_*.extxyz`, so they are suitable for periodic monitoring.

Geometry sanity:

```bash
uv run --with ase --with numpy python scripts/eval_structure_sanity.py data/processed/<RUN_ID> SiO2
uv run --with ase --with numpy python scripts/eval_structure_sanity.py data/processed/<RUN_ID> SiON
```

Outputs include:

- number of trajectories checked;
- phase and phase step from `progress.json` if available;
- minimum interatomic distances;
- count of pairs below 1.0 Å and 1.2 Å;
- mean Si/O/N coordination proxies;
- `passed` flag for hard close-contact checks.

Amorphization/topology evaluator:

```bash
uv run --with ase --with numpy python scripts/eval_amorphization.py data/processed/<RUN_ID> SiO2
uv run --with ase --with numpy python scripts/eval_amorphization.py data/processed/<RUN_ID> SiON
```

Requires:

```text
data/processed/<RUN_ID>/initial_seed_normalized.extxyz
```

Outputs include:

- RMS and max displacement from initial seed;
- initial network-bond retention fraction;
- new-bond fraction;
- bond/angle disorder proxies;
- coordination fractions;
- interpretation:
  - `thermal_distortion_not_topologically_amorphous`
  - `partial_disorder_some_bond_exchange`
  - `substantial_disorder`
  - `strong_topological_amorphization`

Use the sanity script first. If it fails close-contact checks, report the run as suspect before interpreting amorphization. Use the amorphization script to support decisions such as whether SiO2 needs stronger friction, longer premelt, or a higher-temperature profile.

### Progress parsing policy

Prefer explicit phase/step lines from the batch script. The ideal log should contain parseable lines like:

```text
phase: melt
melt step: 1760 / 5000
total: 4760 / 13000
```

or:

```text
phase=melt phase_step=1760 phase_total=5000 total_step=4760 total_steps=13000
```

Convert steps to simulated time with:

```text
sim_time_fs = step * timestep_fs
sim_time_ps = sim_time_fs / 1000
```

For ETA, estimate recent wall-clock seconds per MD step from timestamped log lines or recently written trajectory frames. If logs are not timestamped, use file modification times and frame/step counts as a rough estimate and label ETA as approximate. If no reliable step timing is available, report progress without ETA.

Recommended summary format:

```text
Update for <RUN_ID> on <host>:
- status: running / finished / failed / unknown
- phase: melt
- phase progress: 1760 / 5000 steps = 1.760 / 5.000 ps = 35.2%
- total progress: 4760 / 13000 steps = 4.760 / 13.000 ps = 36.6%
- observed speed: ~X s/step over last Y steps
- ETA current phase: ~...
- ETA total: ~...
- latest geometry sanity: passed yes/no, min distances, coordination summary
- amorphization/topology: interpretation, bond retention, new-bond fraction
- latest log warnings/errors: ...
- latest files: ...
```

### After monitoring

When the monitor loop ends, ask whether to:

1. continue monitoring for another bounded interval;
2. stop monitoring;
3. inspect outputs more deeply;
4. start post-run validation if the job is complete.

## Paper caveat

If current/reference runs with `KIM_TAU_FS=5000` are used, report that weak coupling explicitly. Prefer restarted/patched calculations with velocity/restart logging and corrected τ (`1000 fs` or approved `500 fs`) for final report-quality results.
