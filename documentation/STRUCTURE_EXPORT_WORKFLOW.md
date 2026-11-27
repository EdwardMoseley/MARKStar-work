# MARK* structure-export workflow

## Purpose and scope

This note describes exactly what the current Python workflow does after
`KStar.run()` returns. It documents the current behavior, what the exported
files mean, why export can continue long after K* scoring has finished, and
which parts could be optimized later.

The implementation is in `markstar_scan.py`, principally in
`export_structures()`. The sequential driver is in `markstar_sequential.py`;
it uses the resulting files to choose a structure to hand off to the next
ligand position.

Structure export is a separate post-scoring operation. Achieving the requested
K* epsilon does **not** finish this export: epsilon controls the partition
function approximation, not exhaustive ranking of low-energy structures.
The exporter does not change K* scores or improve their epsilon.

## Current output contract

For each sequence returned by K*, the exporter aims to write up to `top_k`
(default 10) lowest-energy complex structures for that sequence. These are
the lowest calculated energies among all finite-energy configurations in the
sequence's configured, discrete RC search space, after minimizing/evaluating
each assignment with the complex conformation-energy calculator.

Important qualifications:

- `top_k` is **per returned sequence**, not the number of amino-acid
  identities to export.
- The result is exhaustive over the configured discrete RC assignments for
  that sequence. It is not proof of a global minimum over all continuous
  coordinates, all possible conformations, or the physical energy landscape.
- The energy calculator includes the configured model and force field. These
  energies are used to rank conformations within a sequence; they are not K*
  binding scores and should not be used to rank different mutations as
  binding affinities.
- The ligand's configured local flexibility and bounded
  `TranslateRotate(10, 2.0)` degrees of freedom are part of the conformational
  space and calculation.
- A sequence with fewer than `top_k` finite-energy assignments produces fewer
  models and a warning. A sequence with no finite-energy assignment raises an
  error. NaN or negative-infinite energy also raises an error; positive
  infinity is skipped.
- If an error or process termination occurs partway through export, files for
  earlier identities and the current identity may remain. Such a partial
  directory is not evidence that every identity finished.

## Inputs to the exporter

`export_structures(osprey, scores, target_id, conf_ecalc, output, top_k,
warnings, on_export)` receives:

1. `scores`: the sequence score results returned by `KStar.run()`. K* scoring
   has already completed and the complete-precision `sequence_scores.csv` has
   already been written by the caller.
2. `target_id`: the mutable chain-B residue identifier for this single
   position.
3. `conf_ecalc`: the minimizing complex conformation-energy calculator. Its
   conformational space contains the protein, ligand strand, configured
   mutable target, flexible neighbors, and bounded ligand rigid-body motion.
4. `top_k`: the number of lowest-energy structures to retain per sequence.
5. `warnings`: score-validation warnings, if any. They are copied into
   `structures/score_validation.txt` and indicated in each output PDB's
   comment; they do not stop export by themselves.
6. `on_export`: a callback used by the run manifest to record an identity
   after its PDB and corresponding structure-manifest rows have been written.

The caller first sets the per-attempt run manifest phase to
`exporting_structures`, then invokes the exporter. Only after all identities
have exported does it raise the final score-validation error if score-quality
problems were found. This is why a completed score CSV can coexist with a
still-running attempt manifest and a growing structures directory.

## Exact work performed for each sequence

The current implementation performs these steps in the order returned by
K\*; it does not reorder identities by their K* upper bound before export.

1. **Validate the identity.** Convert the target residue name to uppercase.
   Reject duplicate identities and names that are not alphabetic, to avoid
   writing ambiguous or unsafe filenames.
2. **Build the sequence-specific RC lists.** Call
   `result.sequence.makeRCs(conf_ecalc.confSpace)`. For each position in the
   complex conformational space, collect the RC indexes allowed by this
   sequence. The target's identity is fixed to this sequence; other positions
   retain the allowed conformations set up for the run.
3. **Count the discrete search space.** Multiply the number of RCs at every
   position:

   ```text
   total_conformations = product(number_of_RCs_at_each_position)
   ```

   This is the count printed in messages such as
   `Enumerating 7560 complex conformations for B2=LYS...`. It is a count of
   discrete RC assignments, not a count of K* search nodes or a number of
   structures already written.
4. **Enumerate every assignment.** Form the Cartesian product of the
   per-position RC lists. For each assignment, call
   `ConfAnalyzer.analyze(assignments)` using the complex energy calculator.
   That analysis calculates/minimizes the assignment and returns its
   calculated complex energy and molecular structure. The exporter prints
   progress every 100 assignments.
5. **Validate and rank its energy.**
   - If energy is NaN or negative infinity, stop with an error.
   - If energy is positive infinity, omit the assignment from ranking.
   - Otherwise, count it as finite and retain it if it belongs among the
     `top_k` smallest energies seen so far.

   A bounded-size heap keeps at most `top_k` analyses in memory while all
   assignments are visited. The heap key retains lower energies first and
   breaks exact energy ties by earlier enumeration order.
6. **Order the retained models.** Sort the retained assignments by increasing
   calculated energy; their output ranks start at 1. Thus model 1 has the
   lowest calculated finite energy found for that sequence.
7. **Write a multi-model PDB.** Add each retained molecule to an ensemble and
   call OSPREY `PDBIO.writeFile()`. The output is
   `structures/<IDENTITY>.pdb`; the file contains one PDB model per retained
   assignment and a comment identifying the sequence and the exhaustive-RC
   ranking. If score validation found problems, the comment also says
   `MARK* SCORE VALIDATION FAILED`.
8. **Record the export.** Append one row per model to
   `structures/manifest.tsv`, including sequence, rank, calculated energy,
   RC assignment, filename, total RC combinations, and number of finite
   combinations. Flush the manifest, then update the run manifest's
   `exported_identities` list through `on_export`.
9. **Warn if fewer than requested.** If the number of retained models is less
   than `top_k`, print a warning with the number available.

The loop then starts the next K*-returned sequence and repeats the whole
process. It does not stop once a sequence reaches K* epsilon, because K*
epsilon was reached in the earlier scoring phase and does not establish that
the lowest-energy RC assignments have been found.

## Files and progress indicators

For one attempt, the relevant outputs are:

- `sequence_scores.csv`: full-precision K* bounds, score-estimated flag,
  statuses, and effective epsilon for all sequences that K* returned. Its
  presence means scoring returned and the caller wrote the results; it does
  not mean structure export is complete.
- `kstar.results.tsv`: OSPREY's score report. It is not the structure-export
  progress record.
- `structures/<IDENTITY>.pdb`: multi-model PDB for an identity whose export
  completed.
- `structures/manifest.tsv`: one row per PDB model successfully written.
- `structures/score_validation.txt`: score-quality warnings captured by the
  exporter, separate from the K* and structure manifests.
- `run_manifest.csv`: `phase=exporting_structures` while exporting;
  `exported_identities` grows after each identity is written. `status` remains
  `running` until the attempt exits or an error is recorded.
- `attempt_NN.log`: detailed progress, including the identity currently being
  enumerated and its `evaluated X/Y` count.

The multi-model PDB for the current identity is written only after all of that
identity's assignments have been evaluated. During enumeration, progress
messages alone do not mean a partial PDB is available for that identity.
Earlier identities' PDBs may already exist.

For example, when the log says:

```text
Enumerating 7560 complex conformations for B2=LYS...
B2=LYS: evaluated 1200/7560 conformations.
```

K* scoring for B2 has already produced its result rows, and the exporter is
partway through the exhaustive structure-ranking pass for LYS. It has not yet
written `structures/LYS.pdb`.

## How the sequential driver consumes these files

The sequential driver waits for the single-position subprocess to exit before
selecting a handoff. It reads `sequence_scores.csv`, discards upper bounds
that are non-finite or non-positive, and ranks remaining candidates by
descending K* upper bound (exact decimal comparison; identity breaks ties).
It then visits candidates in that order:

1. Look for `structures/<IDENTITY>.pdb` from the completed attempt.
2. Extract its first model, which is the exporter's lowest-energy model for
   that identity.
3. Validate that residue IDs and all non-target identities match the input,
   and that the target has the expected identity.
4. Select the first candidate with a valid model as `next_input.pdb`.
5. If there is no usable candidate/model, skip the position and carry its
   input PDB forward unchanged.

Consequently, a high-ranked K* candidate whose PDB has not been exported yet
cannot be used early by the current sequential driver. The attempt does not
exit, and the driver does not start the next ligand position, until all
returned identities have completed export (or export fails).

## Cost and optimization opportunities

The dominant extra work here is not producing PDB text. It is invoking
`ConfAnalyzer.analyze()` for every RC assignment for every returned identity,
including the minimization/energy calculation. Runtime grows with the sum of
the sequence-specific products of per-position RC counts. Translation/rotation,
more flexible residues, and larger rotamer libraries can increase these
products sharply. `top_k` currently limits retained memory and output models,
but **does not reduce assignments evaluated**.

Possible future changes have different output guarantees:

| Optimization | Potential benefit | Guarantee or behavior change |
| --- | --- | --- |
| Export only the highest-ranked usable K* candidate | Avoid structure export for other identities; can shorten a sequential step substantially. | Preserve selection semantics only if candidates are tried in K* upper-bound order and the next candidate is exported when the leading candidate has no valid structure. A single candidate-only attempt must define what to do if its PDB is absent or invalid. |
| Export a representative structure as soon as a score is available | Provide a quick visualization or handoff without waiting for exhaustive ranking. | It is not the exact lowest-energy model unless the search proves that property. Label it as a representative/search-encountered model, not an exhaustive top-k result. |
| Use an energy-ordered or lower-bound-pruned search | Potentially avoid evaluating assignments that cannot enter the top-k. | Exact top-k is preserved only if the pruning bounds are admissible for the same minimized energy objective and the stopping proof accounts for continuous minimization and all remaining assignments. A heuristic bound makes the result approximate. |
| Stream per-sequence scoring and export | Overlap scoring and structure work, or start export sooner. | Requires an API/callback or refactor that exposes completed sequence results. It does not by itself reduce exhaustive work and can contend for CPU/memory with active K* scoring. |
| Reduce `top_k` | Less heap retention and smaller PDBs. | Does not reduce the number of assignments evaluated in the current implementation. |
| Reduce flexibility or RC libraries | Reduces the Cartesian-product search space. | Changes the modeled conformational space and scientific calculation; compare results as a different setup. |
| Stop after a fixed assignment/time budget | Bound wall-clock cost. | Results become approximate/incomplete. Record evaluated/total counts and do not claim exhaustive top-k. |

For a future optimization, first decide which contract is needed:

1. **Visualization:** one reasonable structure quickly.
2. **Sequential handoff:** a valid structure for the highest-ranked usable
   K* identity, with fallback if it cannot be produced.
3. **Exact within configured RC space:** the current exhaustive top-k behavior.

These are different goals. A faster implementation should record the selected
contract, energy objective, number of assignments considered, whether
continuous minimization was used, and whether top-k is exact or approximate.

## Error and interruption behavior

The exporter raises on invalid identity, duplicate identity, NaN or
negative-infinite energy, and no finite-energy assignments. Positive-infinite
energies are ignored. It writes each identity's PDB and manifest rows only
after finishing that identity's enumeration. Earlier identity outputs are
retained if a later identity fails; do not treat them as a completed scan.

The driver currently recognizes a narrow final score-validation failure as
reusable only when scoring and structure export completed and the expected
score and structure manifests exist. Other nonzero exits, including failures
during enumeration, do not provide usable results for candidate selection.
Preserve the attempt log and manifests when diagnosing an interrupted or
failed export.
