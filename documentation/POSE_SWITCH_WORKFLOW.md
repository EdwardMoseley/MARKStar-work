# Sequential MARK* workflow with optional ligand pose flexibility

## Purpose and isolation

The scripts in `../pose-switch-workflow/` are a separate copy of the sequential
workflow. They add a switch controlling whole-ligand rigid-body motion without
changing the original scripts used by other jobs. The scanner is
`markstar_scan.py`; `markstar_sequential.py` invokes that scanner using the
same Python interpreter as the driver. The copied scripts otherwise retain the
scoring, export, and handoff behavior described in
[Sequential implementation](SEQUENTIAL_IMPLEMENTATION.md) and
[Structure export workflow](STRUCTURE_EXPORT_WORKFLOW.md).

Both scripts accept `--no-translation-rotation`. Without the switch they
retain the original default: `StrandFlex.TranslateRotate(10, 2.0)` is attached
to chain B in both the ligand-only and protein-ligand conformational spaces.
It supplies three rotation degrees of freedom bounded by 10 degrees and three
translation degrees of freedom bounded by 2.0 Å, each relative to the input
pose. With the switch, chain B is passed to those spaces without this strand
flexibility; the protein-only space is unchanged in both modes. This prevents
whole-ligand rigid-body translation and rotation, **not** local side-chain
or other residue-level movement, so ligand atoms need not remain fixed.

The target and the selected neighbors still use continuous residue
conformational flexibility, including library and wild-type rotamers.
The switch is forwarded to every scanner subprocess, including any no-PRO
retry. It is not a switch for mutation, neighbor selection, or minimization.

## Parameters for the new MARK2 unforced run

The starting model is `../MARK2_tau_unforced_pilot_model_0.clean.pdb`,
not the final model of the prior run. Its SHA-256 at submission was
`02b2125ea9582031c4b525da67ff4c086cc811743b7bd051504f598219fddce9`.
Chain A is protein and chain B is the ligand. The workflow enumerates the
15 chain B positions in input order starting at B1. At each position it uses
the current model, permits that position to mutate, and selects at most five
additional residues with CA distance at most 4.0 Å. Therefore there can be up
to six flexible positions including the target. Neighbors can be in either
chain, may change at each step, and may be fewer than five; for the initial
B1 setup only B2 was within the cutoff.

The CPU count is 4, JVM heap is 4096 MiB, epsilon is 0.683, and top-k is 10.
These settings and the input match the earlier MARK2 unforced run; disabling
translation/rotation is the intentional scientific parameter change.
The Slurm allocation is also the same: `compsci`, 4 CPUs, 8 GB memory, and
30 days. The prior output was
`../sequential-mark2-unforced-flex5-tr10deg-2A-eps0683-20261123/`;
the new output is
`../sequential-mark2-unforced-no-tr-flex5-eps0683-20261202/`.

The submitted command, run from `MARKStar-work` after verifying that neither
the output directory nor the log existed, was:

```bash
sbatch --parsable --job-name=markstar-mark2-unforced-no-tr \
  --partition=compsci --cpus-per-task=4 --mem=8G --time=30-00:00:00 \
  --chdir=/home/users/etm33/src/OSPREY3/MARKStar-work \
  --output=/home/users/etm33/src/OSPREY3/MARKStar-work/sequential-mark2-unforced-no-tr-flex5-eps0683-20261202.slurm.log \
  --wrap='/home/users/etm33/miniconda3/envs/osprey-jdk17-cckstar-vtk93/bin/python -u /home/users/etm33/src/OSPREY3/MARKStar-work/pose-switch-workflow/markstar_sequential.py --pdb /home/users/etm33/src/OSPREY3/MARKStar-work/MARK2_tau_unforced_pilot_model_0.clean.pdb --output /home/users/etm33/src/OSPREY3/MARKStar-work/sequential-mark2-unforced-no-tr-flex5-eps0683-20261202 --max-flex 5 --radius 4.0 --cpus 4 --heap-mib 4096 --epsilon 0.683 --top-k 10 --no-translation-rotation'
```

Slurm returned job **14020816**. Use `squeue -j 14020816` for live
scheduler status and `sacct -j 14020816` for accounting. Do not resubmit the
command as written: a fresh run requires a different, non-existent output
directory and log name.

## Calculation, retries, and output

Each step attempts all 20 identities first. If that subprocess fails or
reports unsupported PRO, the driver retries excluding PRO; this is then a
19-identity calculation, not a complete 20-identity scan. In the new run the
initial B1 all-identity attempt failed with unsupported PRO and the no-PRO
retry started. Consult the attempt logs and manifests for later outcomes.

The driver ranks usable candidates by finite positive K* upper bound using
exact decimal ordering, then hands off the first exported model of the
best-ranked candidate with a valid structure. Export exhaustively enumerates
discrete complex conformations for returned identities, minimizes them, and
retains at most top-k models per identity; top-k does not cap enumeration.
This can be expensive. When no usable candidate and valid structure are
available, the input is carried forward and the step is marked skipped.
Warnings and skipped steps can cause a final exit code of 1 even when all
positions were visited. See the existing sequential documentation for score
validation and detailed failure handling.

`workflow_manifest.csv` records all steps, their input/output paths and hashes,
selected flexible residues, attempts, scores, warnings, and status. Individual
attempts have their own `run_manifest.csv`, logs, score files and structure
exports. A selected step's `next_input.pdb` is the handoff to the next step;
the last selected handoff is not necessarily at the last step if that step is
skipped. A running or warning-bearing manifest is not proof of completion or
successful optimization.

Both workflow and attempt manifests record
`translation_rotation_enabled`, `translation_rotation_max_rotation_degrees`,
and `translation_rotation_max_translation_angstrom`. Enabled mode writes
`True`, `10.0`, and `2.0`; disabled mode writes `False` and empty bounds.
Empty bounds mean the rigid-body motion is disabled, not zero-width motion.
The input PDB and scanner SHA-256 are recorded for provenance.

## Resume behavior

Resume requires `--resume-manifest` and `--resume-after` together, the same
initial PDB and numerical options, a new output directory, and the same pose
mode. For a disabled-mode checkpoint include `--no-translation-rotation` in
the continuation command too. The driver validates completed reused steps,
their input and output hashes and handoff chain, the scanner hash, the pose
flag, and the bounds (which must be empty when disabled). The scanner hash
differs from the original workflow, so its checkpoints cannot be reused with
this copy even if their pose settings match. Stop the source job before
resuming and retain its output: reused rows continue to reference its files.
The driver hash is recorded but is not itself a resume compatibility check.

## Verification

From `../pose-switch-workflow/`, run:

```bash
/home/users/etm33/miniconda3/envs/osprey-jdk17-cckstar-vtk93/bin/python \
  -m unittest -q test_markstar_scan test_markstar_sequential
```

On 2026-12-02 this ran 21 tests successfully, with one optional test skipped.
Focused tests include pose settings in manifests, flag forwarding to both
attempt types, compatible disabled-mode resume, pose mismatch, and
inconsistent disabled bounds.

In addition, both modes were run through the installed OSPREY 3.3-dev
`--setup-only` path on the original MARK2 unforced input at B1 with the
parameters above. Instrumenting the actual constructed Java
`SimpleConfSpace.strandFlex` maps showed no strand-flex entries in any of
the three spaces in disabled mode; in enabled mode, exactly one
`StrandFlex$TranslateRotate` entry appeared in each of the ligand and complex
spaces and none in the protein space. This verifies space construction, not
completion, convergence, scores, or the physical quality of the full run.
