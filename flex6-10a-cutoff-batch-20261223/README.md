# Flex6 MARK* batch with a 10 Å neighbor cutoff

## Batch definition

This batch contains four independent sequential MARK* runs, each beginning
from its original pilot PDB:

1. PKN2 forced
2. PKN2 unforced
3. MARK2 forced
4. MARK2 unforced

It uses the same settings as the previous no-translation/rotation Flex6
batch, changing only the neighbor cutoff from 4.0 Å to 10.0 Å. In particular,
neighbor selection is **not restricted to chain A**: eligible residues may
come from either chain, including multiple non-target Chain B residues.

## Flexibility definition

At each chain B position, the target residue is continuously flexible and may
mutate across the 20 standard amino-acid identities. In addition, the workflow
selects up to **five** nearest residues other than the target whose
CA-to-CA distance is at most 10.0 Å. Those additional residues may be in
Chain A or Chain B. Neighbors are kept at their current amino-acid identity
(wild type for that step) but receive local continuous residue flexibility.
Thus, up to six residues total can be locally flexible: the mutation target
plus five additional neighbors. The target's sequence identity may change;
neighbor identities are not mutated by that position's scan.

Whole-ligand rigid-body translation and rotation remain disabled. This does
not freeze the target or any selected Chain B neighbor: their local residue
conformations can still vary. Neighbor selection is recalculated at each
position using that step's current handoff structure.

## Initial B1 selections

The following lists come from `--dry-run` on each original input using the
same `--neighbors 5 --radius 10.0` selection rule as the batch:

| Structure | Mutation target | Selected additional neighbors (chain, residue, CA distance) |
| --- | --- | --- |
| PKN2 forced | HIS B1 | GLU B2 (3.799 Å), GLU A206 (5.668 Å), PRO A210 (5.850 Å), SER A207 (6.649 Å), ILE B3 (6.682 Å) |
| PKN2 unforced | HIS B1 | GLU B2 (3.805 Å), PRO A210 (5.866 Å), GLU A206 (5.908 Å), ILE B3 (6.634 Å), SER A207 (6.778 Å) |
| MARK2 forced | ASN B1 | VAL B2 (3.791 Å), SER B4 (5.223 Å), LYS B3 (5.581 Å), LYS B5 (6.348 Å), ILE B6 (8.877 Å) |
| MARK2 unforced | ASN B1 | VAL B2 (3.795 Å), VAL A98 (5.618 Å), LYS B3 (6.447 Å), SER A203 (6.616 Å), GLY A202 (7.317 Å) |

These are only the starting-position B1 selections. The actual residues
selected later in each trajectory are logged per position in the workflow
manifest. Up to five is a maximum; fewer neighbors are used if fewer satisfy
the distance cutoff.

## Shared scientific and computational parameters

| Setting | Value |
| --- | --- |
| Starting PDB | Original input listed below, not a prior final structure |
| Scan order | All 15 Chain B positions in input order |
| Maximum additional neighbors | 5 |
| Maximum flexible residues total | 6 (target plus neighbors) |
| Neighbor cutoff | 10.0 Å, CA-to-CA, inclusive |
| Neighbor chains | A and B |
| Ligand translation/rotation | Disabled |
| CPU allocation | 4 |
| JVM heap | 4096 MiB |
| Requested MARK* epsilon | 0.683 |
| Top-k structure export | 10 per identity |
| Slurm partition | `compsci` |
| Slurm memory/time | 8 GB / 30 days per run |

The sequential design is greedy and path-dependent: each selected exported
structure becomes the starting model for the next ligand position. Each step
first attempts 20 identities; if PRO is unsupported or an attempt fails, the
workflow may retry without PRO, which is a 19-identity retry and is recorded.
OSPREY-unmatched residues are logged and removed from subsequent handoff PDBs
by the unmatched-residue workflow.

## Inputs and outputs

| Member | Original input | New output directory |
| --- | --- | --- |
| PKN2 forced | [`PKN2_SAV1_forced_pilot_model_0.clean.pdb`](../PKN2_SAV1_forced_pilot_model_0.clean.pdb) | [`sequential-pkn2-forced-no-tr-flex6-r10-eps0683-20261223`](../sequential-pkn2-forced-no-tr-flex6-r10-eps0683-20261223/) |
| PKN2 unforced | [`PKN2_SAV1_unforced_pilot_model_0.clean.pdb`](../PKN2_SAV1_unforced_pilot_model_0.clean.pdb) | [`sequential-pkn2-unforced-no-tr-flex6-r10-eps0683-20261223`](../sequential-pkn2-unforced-no-tr-flex6-r10-eps0683-20261223/) |
| MARK2 forced | [`MARK2_tau_forced_pilot_model_0.clean.pdb`](../MARK2_tau_forced_pilot_model_0.clean.pdb) | [`sequential-mark2-forced-no-tr-flex6-r10-eps0683-20261223`](../sequential-mark2-forced-no-tr-flex6-r10-eps0683-20261223/) |
| MARK2 unforced | [`MARK2_tau_unforced_pilot_model_0.clean.pdb`](../MARK2_tau_unforced_pilot_model_0.clean.pdb) | [`sequential-mark2-unforced-no-tr-flex6-r10-eps0683-20261223`](../sequential-mark2-unforced-no-tr-flex6-r10-eps0683-20261223/) |

All four inputs are the original clean pilot models. Their hashes are:

| Input | SHA-256 |
| --- | --- |
| PKN2 forced | `2065c04ce70816875ccbfda9de7e35cbbe93c7c79b09b5dea5ef80b24cae4a47` |
| PKN2 unforced | `23638da51c290743fb2fa28692d005fab093ffdfbaf031a094e86cecb257c6d9` |
| MARK2 forced | `42078e5da2c27556aee1f6baa0b03c487349ee543b3acdd63f8b454a2989d40c` |
| MARK2 unforced | `02b2125ea9582031c4b525da67ff4c086cc811743b7bd051504f598219fddce9` |

## Where flexibility is logged

The sequential `workflow_manifest.csv` has one row per ligand position. Its
`flexible_residues` JSON field lists every configured candidate residue for
that step: target and neighbor IDs, residue names, chain IDs encoded in the
IDs, roles, and CA distances. The same row records the chosen identity,
attempt details, scores, warnings, and input/output PDB hashes.

Each individual scan's `step_NNN/attempt_NN/run_manifest.csv` has one record
per target or selected neighbor, with explicit `chain`, `role`,
`distance_to_target_ca_angstrom`, `flexibility`, `allowed_identities`, and
`configuration` fields. The target is marked as allowed to use the requested
amino-acid identities; each neighbor is `wild_type_only`. If OSPREY removes an
unmatched residue, it is listed and marked `unmatched_removed`, so the
configured flexibility can be distinguished from the initial neighbor list.
This documents the selected flexible residues and allowed identities; it
does not enumerate every continuous conformation explored during MARK*.

## Score interpretation

The selector ranks finite positive K* upper bounds and chooses the highest
candidate with a valid exported structure. That policy does not prove that
all approximations achieved the requested epsilon or that the top candidates
are decisively separated. Earlier runs recorded effective-epsilon warnings;
inspect each position's warnings and attempt score CSVs before interpreting a
selected sequence. A skipped position carries its current input model forward.

## Reproducible command

Each run uses the isolated no-translation/rotation unmatched-residue workflow
copy and the environment
`/home/users/etm33/miniconda3/envs/osprey-jdk17-cckstar-vtk93`:

```bash
/home/users/etm33/miniconda3/envs/osprey-jdk17-cckstar-vtk93/bin/python -u \
  /home/users/etm33/src/OSPREY3/MARKStar-work/flex6-no-translation-rotation-workflow/markstar_sequential.py \
  --pdb /absolute/path/to/original_input.clean.pdb \
  --output /absolute/path/to/new-output-directory \
  --max-flex 5 --radius 10.0 --cpus 4 --heap-mib 4096 \
  --epsilon 0.683 --top-k 10 --no-translation-rotation
```

Job IDs and log links are recorded here after submission.

### Submission record

Submitted 2026-12-23. At initial verification all four jobs were `RUNNING`;
their B1 workflow rows and attempt manifests recorded the expected Flex6,
10 Å, all-chain neighbor settings.

| Structure | Job ID | Status at verification | Slurm log |
| --- | ---: | --- | --- |
| PKN2 forced | `14361517` | Running | [`sequential-pkn2-forced-no-tr-flex6-r10-eps0683-20261223.slurm.log`](../sequential-pkn2-forced-no-tr-flex6-r10-eps0683-20261223.slurm.log) |
| PKN2 unforced | `14361518` | Running | [`sequential-pkn2-unforced-no-tr-flex6-r10-eps0683-20261223.slurm.log`](../sequential-pkn2-unforced-no-tr-flex6-r10-eps0683-20261223.slurm.log) |
| MARK2 forced | `14361519` | Running | [`sequential-mark2-forced-no-tr-flex6-r10-eps0683-20261223.slurm.log`](../sequential-mark2-forced-no-tr-flex6-r10-eps0683-20261223.slurm.log) |
| MARK2 unforced | `14361520` | Running | [`sequential-mark2-unforced-no-tr-flex6-r10-eps0683-20261223.slurm.log`](../sequential-mark2-unforced-no-tr-flex6-r10-eps0683-20261223.slurm.log) |
