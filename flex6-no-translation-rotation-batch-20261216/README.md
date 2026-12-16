# Flex6 MARK* batch without ligand translation/rotation

## Batch summary

This batch consists of four sequential MARK* workflows using the same
parameterization, with whole-ligand rigid-body translation and rotation
disabled:

| Structure | Batch member | Status |
| --- | --- | --- |
| MARK2 unforced | Existing reference run | Complete: all 15 ligand positions selected. |
| MARK2 forced | New batch run | Job `14275718`, running; B1 selected. |
| PKN2 unforced | New batch run | Job `14275719`, running. |
| PKN2 forced | New batch run | Job `14275720`, running. |

The reference was the completed run
[`sequential-mark2-unforced-no-tr-flex5-eps0683-20261202`](../sequential-mark2-unforced-no-tr-flex5-eps0683-20261202/).
It is included as the first member for comparison, not restarted or modified.
The three new runs start from their original `*_pilot_model_0.clean.pdb`
inputs, not from any previous final structure. They use independent output
directories and Slurm logs. Existing translation/rotation-enabled jobs are
not changed.

## What “Flex6” means

The scanner's `--max-flex 5` means at most **five additional neighboring
residues** plus the mutation target. Thus, up to six residues can be flexible
per position; the workflow is named **Flex6** to describe that total. The
five additional residues are selected from either chain by inclusive
CA-to-CA distance at most 4.0 Å. Fewer than five may be within range, and
the selected neighbors can differ at each position. The target residue itself
is always flexible and is considered for all 20 standard amino-acid
identities. If OSPREY cannot mutate the target to PRO, that step retries
without PRO (19 identities); the retry and any resulting incompleteness are
recorded.

“No translation/rotation” disables only the six whole-chain-B rigid-body
degrees of freedom. It does **not** disable continuous local residue
flexibility, rotamers, target mutation, or neighbor flexibility. MARK* still
uses the original chain A/chain B starting pose and coordinates as its input.

## Shared scientific and computational parameters

All four members use:

| Setting | Value |
| --- | --- |
| Initial model | Original structure listed in the batch table below |
| Scan order | Every chain B position, in input PDB order (15 positions) |
| Flexible residues | Target + up to 5 neighbors (Flex6 total) |
| Neighbor cutoff | 4.0 Å, CA-to-CA |
| Ligand rigid-body motion | Disabled (`--no-translation-rotation`) |
| Target identities | 20 standard amino acids, subject to unsupported-PRO retry |
| CPU allocation | 4 CPUs |
| JVM heap | 4096 MiB |
| MARK* epsilon | 0.683 |
| Export top-k | 10 structures per identity |
| Slurm allocation for new runs | `compsci`, 4 CPUs, 8 GB RAM, 30 days |

The workflows are sequential and greedy: after each position, the selected
exported structure becomes the next position's input. Mutations can therefore
accumulate; later scores are evaluated against the current handoff structure,
not independent copies of the initial structure.

## Inputs and run paths

| Member | Input PDB | New output directory |
| --- | --- | --- |
| MARK2 unforced (reference) | [`MARK2_tau_unforced_pilot_model_0.clean.pdb`](../MARK2_tau_unforced_pilot_model_0.clean.pdb) | [`sequential-mark2-unforced-no-tr-flex5-eps0683-20261202`](../sequential-mark2-unforced-no-tr-flex5-eps0683-20261202/) |
| MARK2 forced | [`MARK2_tau_forced_pilot_model_0.clean.pdb`](../MARK2_tau_forced_pilot_model_0.clean.pdb) | [`sequential-mark2-forced-no-tr-flex6-eps0683-20261216`](../sequential-mark2-forced-no-tr-flex6-eps0683-20261216/) |
| PKN2 unforced | [`PKN2_SAV1_unforced_pilot_model_0.clean.pdb`](../PKN2_SAV1_unforced_pilot_model_0.clean.pdb) | [`sequential-pkn2-unforced-no-tr-flex6-eps0683-20261216`](../sequential-pkn2-unforced-no-tr-flex6-eps0683-20261216/) |
| PKN2 forced | [`PKN2_SAV1_forced_pilot_model_0.clean.pdb`](../PKN2_SAV1_forced_pilot_model_0.clean.pdb) | [`sequential-pkn2-forced-no-tr-flex6-eps0683-20261216`](../sequential-pkn2-forced-no-tr-flex6-eps0683-20261216/) |

Input SHA-256 values at batch setup:

| Input | SHA-256 |
| --- | --- |
| MARK2 unforced | `02b2125ea9582031c4b525da67ff4c086cc811743b7bd051504f598219fddce9` |
| MARK2 forced | `42078e5da2c27556aee1f6baa0b03c487349ee543b3acdd63f8b454a2989d40c` |
| PKN2 unforced | `23638da51c290743fb2fa28692d005fab093ffdfbaf031a094e86cecb257c6d9` |
| PKN2 forced | `2065c04ce70816875ccbfda9de7e35cbbe93c7c79b09b5dea5ef80b24cae4a47` |

### Unmatched template residues

The new runs use an isolated copy of the unmatched-residue workflow, with
pose flexibility disabled. If OSPREY cannot match an input residue to a
template, this workflow logs it, excludes it from OSPREY's conformational
spaces, and removes it from subsequent handoff PDBs. Setup-only validation
observed `MET A260` as unmatched in the MARK2 forced input and `HIS A100` in
the PKN2 unforced input. No unmatched residue was reported for PKN2 forced.
The MARK2 unforced reference had no unmatched-residue issue. Check each
attempt's `run_manifest.csv` and each workflow's `unmatched_residues` field
for the authoritative run record.

## Implementation and validation

The three new jobs use the isolated scripts in
[`flex6-no-translation-rotation-workflow`](../flex6-no-translation-rotation-workflow/),
copied from the unmatched-residue workflow and updated to accept
`--no-translation-rotation`. Existing workflow copies and active jobs were
left untouched. The workflow manifest records the pose setting as `False`
with empty rotation/translation bounds, and resume validation requires the
same setting. New jobs must resume into a new output directory; preserve the
source output and its artifacts.

The conda environment is
`/home/users/etm33/miniconda3/envs/osprey-jdk17-cckstar-vtk93`. The copied
workflow tests passed: **24 tests, 1 optional skip**. Real OSPREY 3.3-dev
setup-only checks passed for all three new inputs. They confirmed no
`StrandFlex` pose degrees of freedom in the protein, ligand, or complex spaces.
The same disabled-mode space construction was previously verified for MARK2
unforced.

## Important score-interpretation caveat

The existing selection policy ranks finite positive K* upper bounds and
selects the highest-ranked candidate with a usable exported structure. It
does not prove that the winning mutation is superior when candidate ranges
overlap. More importantly, earlier no-translation/rotation runs emitted
effective-epsilon validation warnings despite requesting epsilon 0.683.
This can indicate that OSPREY did not achieve the requested approximation
tolerance. The workflow records those warnings and may still select finite
bounds from a validation-only-failed attempt. Treat the scores and selected
mutations accordingly; a completed sequence of selected structures is not,
by itself, evidence that every score met epsilon.

Individual attempt logs, score CSVs, exports, and manifests are kept in each
output directory. The workflow manifest records position status, selected
identity, bounds, warnings, hashes, and attempt provenance. A process may
exit nonzero because of warnings after visiting all positions.

## Reproducible command for each new member

From `MARKStar-work`, substitute the matching input and output paths:

```bash
/home/users/etm33/miniconda3/envs/osprey-jdk17-cckstar-vtk93/bin/python -u \
  /home/users/etm33/src/OSPREY3/MARKStar-work/flex6-no-translation-rotation-workflow/markstar_sequential.py \
  --pdb /absolute/path/to/initial_model.clean.pdb \
  --output /absolute/path/to/new-output-directory \
  --max-flex 5 --radius 4.0 --cpus 4 --heap-mib 4096 \
  --epsilon 0.683 --top-k 10 --no-translation-rotation
```

The exact script location, parameter values, output paths, and Slurm job IDs
are recorded below.

### Submission record

Submitted 2026-12-16 to `compsci`, each with 4 CPUs, 8 GB memory, and a
30-day limit:

| Structure | Job ID | Slurm log |
| --- | --- | --- |
| MARK2 forced | `14275718` | [`sequential-mark2-forced-no-tr-flex6-eps0683-20261216.slurm.log`](../sequential-mark2-forced-no-tr-flex6-eps0683-20261216.slurm.log) |
| PKN2 unforced | `14275719` | [`sequential-pkn2-unforced-no-tr-flex6-eps0683-20261216.slurm.log`](../sequential-pkn2-unforced-no-tr-flex6-eps0683-20261216.slurm.log) |
| PKN2 forced | `14275720` | [`sequential-pkn2-forced-no-tr-flex6-eps0683-20261216.slurm.log`](../sequential-pkn2-forced-no-tr-flex6-eps0683-20261216.slurm.log) |

At initial verification, all three were `RUNNING`. Their workflow manifests
record `max_flex_neighbors=5`, radius 4.0 Å, and
`translation_rotation_enabled=False`; the two pose bounds are empty. The
MARK2 forced attempt manifest logged unmatched `MET A260`, in agreement with
setup-only validation.
