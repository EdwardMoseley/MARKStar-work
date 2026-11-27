# MARK* workflow: unmatched residues

## Purpose and version

This is the separate **remove-and-log** version of the MARK* workflow in
`../unmatched-residue-workflow/`. It was created for future jobs without
modifying the scanner or driver already used by the running PKN2 forced and
MARK2 unforced workflows. The original scripts in the work-folder root still
stop when OSPREY reports an unmatched residue; this version does not change
their behavior.

To use the new policy, explicitly run the separate driver:

```bash
cd /home/users/etm33/src/OSPREY3/MARKStar-work
/home/users/etm33/miniconda3/envs/osprey-jdk17-cckstar-vtk93/bin/python -u \
  unmatched-residue-workflow/markstar_sequential.py \
  --pdb MARK2_tau_forced_pilot_model_0.clean.pdb \
  --max-flex 5 --radius 4.0 --cpus 4 --heap-mib 4096 \
  --epsilon 0.683 --top-k 10 \
  --output NEW_OUTPUT_DIRECTORY
```

Choose a new, nonexistent output directory. This is a usage example, not a
record that a job was submitted. For long calculations, submit the command
through Slurm with appropriate resources, and save the scheduler output.
The default initial PDB is still the work-folder PKN2 forced PDB. The
translation/rotation, scoring, candidate-ranking, retry and structure-export
settings are otherwise the same as the original workflow.

## What “unmatched” means

OSPREY assigns templates to the residues in each strand. The installed
OSPREY `Strand` implementation **deletes a residue from its internal strand
molecule** when it cannot assign a template, and reports it in
`nonTemplateResNames`. This is not equivalent to keeping the residue rigid:
its atoms are absent from the model, energy and partition-function
calculations, and from structures exported by OSPREY. This can change the
energetics, connectivity, modeled binding interface, and scientific meaning
of results. A finished calculation is not evidence that deletion was benign.

The original input file is not changed. The new policy permits OSPREY's
removal, does not mark the removed residue flexible, and makes the removal
explicit in the output and handoff. It does not repair or reconstruct the
residue, infer a template, preserve its atoms as a rigid residue, or prove
the resulting model is physically appropriate.

## Setup and flexibility selection

1. As before, the scanner reads the input PDB and picks the target and up to
   the requested number of neighbors by input CA-to-CA distance before
   constructing OSPREY strands.
2. The scanner constructs chain A and B strands. For each, it compares the
   retained OSPREY residue IDs with the input chain, and checks that every
   missing residue corresponds exactly to OSPREY's reported unmatched names.
   An inconsistent report raises an error rather than permitting an
   unexplained deletion.
3. Each missing residue is recorded by PDB ID and input residue name. A
   `WARNING` lists the removed IDs and names. The attempt manifest records
   `unmatched_policy=remove_and_log` and `unmatched_residues` as a JSON list,
   for example `[{"id": "A260", "name": "MET"}]`.
4. If a selected **neighbor** was removed, the scanner does not call
   OSPREY's flexibility API for it. Its per-residue manifest row is marked
   `configuration=unmatched_removed` and `flexibility=not_configured`.
   Selected matched neighbors are configured normally. Neighbor selection is
   not repeated to fill the vacated slot, so the actual count of configured
   neighbors can be below the requested maximum.
5. If the **current mutation target** is unmatched, it cannot be mutated or
   scored: the scanner records the removal and raises an explicit error. The
   existing sequential retry policy may retry without PRO, and if both
   attempts fail the step is skipped with its input carried forward.

`--dry-run` only parses the PDB and picks neighbors; it does not start OSPREY
and cannot detect template failures. `--setup-only` starts OSPREY, reports
the removed residues, and builds the spaces, but does not calculate scores
or write a run manifest.

## Sequential handoff and audit

Each workflow manifest row records `unmatched_policy=remove_and_log` and an
`unmatched_residues` JSON list from the attempt whose results are being
considered. The attempt's own `run_manifest.csv` retains its policy and
full unmatched list, including when that attempt fails. The sequential row
also records a warning when the attempt reports unmatched residues; the
attempt log contains OSPREY's warning and the scanner's ID/name warning.

When selecting a structure, the driver accepts a first-model handoff only if
it contains exactly the expected input residues **minus those reported
unmatched by that attempt**, in the original order, and with no unexpected
identity changes except the intended mutation. Unreported omissions, added
residues, reordered residues, or a reported removal of the mutation target
are rejected. On successful selection, the next input lacks the removed
residues and all following steps use that reduced structure.

If a later chain B target was already removed from a previous successful
handoff, that position is recorded as `skipped` with an explicit reason and
the current input is carried forward. The original ordered position list is
retained for reporting; a removed position is not silently treated as a
successful mutation. If no candidate is selected, the original step input is
carried forward rather than writing an incomplete handoff; subsequent attempts
may therefore report the same unmatched residue again.

Unmatched removals and skipped targets produce workflow warnings. As in the
original workflow, warnings cause a nonzero final workflow exit even when
some steps have successfully selected structures. Inspect the workflow and
attempt manifests, logs, and structures rather than interpreting the process
exit code alone.

## Checkpoints and active jobs

This version uses separate scanner and driver files. The driver records the
scanner and driver hashes, and resume checks require the same scanner hash,
input and existing parameter checks, as well as `unmatched_policy`.
Old-version checkpoints cannot be mixed into this version: their scanner hash
and policy differ. A compatible new-version resume validates the existing
handoff files and their checksums. As in the original workflow, do not edit
the scanner while a run using it is active, because each attempt starts a
new scanner subprocess.

## Validation and limitations

The separate version's standard-library tests exercise recorded unmatched
neighbors, permitted versus unreported handoff omissions, a later unmatched
ligand target, retry/resume behavior, and existing ranking behavior.
OSPREY `--setup-only` was also run successfully on the forced MARK2 input
(reported `A260 MET`) and unforced PKN2 input (reported `A100 HIS`). These
checks verify strand/space setup, not completion of a MARK* calculation,
validity of predicted scores, or scientific suitability of deleting either
residue. No new Slurm job is launched by this change.
