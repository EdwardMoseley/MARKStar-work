# Superseded Flex7 submission

The four Flex7 jobs initially submitted on 2026-12-23 with a 4 Å cutoff
(Slurm jobs 14361389–14361392) were cancelled within 54 seconds after checking
that none of the starting ligand positions had a protein C-alpha within 4 Å.
No MARK* scoring results from those jobs are part of the final batch.

A chain-A-only 10 Å prototype was tested but not submitted. The requested final
batch instead keeps the previous Flex6 neighbor-selection behavior and all
other settings, changing only the cutoff to 10 Å. It permits up to five
additional neighbors selected from either chain, in addition to the flexible
mutation target. See the [Flex6 10 Å batch README](../flex6-10a-cutoff-batch-20261223/README.md)
for the final run configuration, job IDs, outputs, and residue-flexibility
logging details.
