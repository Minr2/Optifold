# Optifold

Current version: v0.1.0

Optifold is an open-source project from ExAnte Labs (https://exantelabs.org/) focused on lowering the time and GPU burden of protein structure prediction for under-resourced labs.

## Optifold Coverage

Optifold Coverage compares two protein structures against one reference using pairwise JSON reports from FoldMason (https://doi.org/10.1126/science.ads6733). Coverage quantifies how many residues of the reference each structure covers, and whether the ranking between the two structures flips once both are evaluated on the same residues.

Instead of solely relying on FoldMason's score, Coverage compares Cα–Cα distances for reference residue pairs within 15 Å using lDDT thresholds, inspired by Mariani et al. (https://doi.org/10.1093/bioinformatics/btt473). It reports scores for each alignment on its own aligned pairs (`Optifold separate`) and restricted to the pairs they share (`Optifold shared`).

## Installation

Requires Python 3.10 or later.

Install the `optifold-coverage` CLI from the repository root:

```bash
python3 -m pip install .
```

Generate two pairwise [FoldMason](https://github.com/steineggerlab/foldmason#quick-start) reports with `--report-mode 2` and default all-column scoring (`--pair-threshold 0`), using the same reference sequence and Cα coordinates in both, then run:

```bash
optifold-coverage a.json b.json
optifold-coverage a.json b.json --out-dir results
```

You can also run `python3 coverage.py a.json b.json` without installing, or `python3 test_coverage.py` to run the test suite. Results print in the terminal by default. However, with `--out-dir results`, Coverage creates a new directory with `report.html` and `positions.tsv`.

## Output & Example

`Shared positions` counts reference residues aligned in both reports, and `Scored in A` & `Scored in B` count columns that FoldMason has a score for. `Reuse shared scores` averages FoldMason column scores that are available at shared positions.

As an example, we used a [ColabFold](https://doi.org/10.1038/s41592-022-01488-1) prediction of FtsY as the reference and aligned it to [6N5J](https://www.rcsb.org/structure/6N5J) (A) and [6FQD](https://www.rcsb.org/structure/6FQD) (B), sharing 270 of 303 reference positions (89.1%):

```text
Original vs shared Same leader (A)
Coverage effect Ranking changed (B to A)
Separate comparison B leads by 1.34 percentage points
Shared comparison A leads by 0.73 percentage points
```

Originally, without restricting to shared positions, B ranked better than A (90.66% vs. 89.31%). Once the 31 positions unique to A were excluded, A rose to 91.38% while B stayed at 90.66%—making A the leading structure again, congruent with FoldMason.

## Acknowledgments

- The FtsY example uses structures from the [Galaxy Training Network SIMORGH tutorial](https://training.galaxyproject.org/training-material/topics/statistics/tutorials/simorgh/tutorial.html).
- Coverage was tested on 3,292 proteins using [AlphaFold DB](https://alphafold.ebi.ac.uk/) structures, [RCSB PDB](https://www.rcsb.org/) structures, and [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html) residue mappings, with structures prepared using [Gemmi](https://gemmi.readthedocs.io/) and [Biopython](https://biopython.org/).
- Developed with assistance from OpenAI Codex for programming and testing.

The project is licensed under [Apache License 2.0](https://github.com/Minr2/Optifold/blob/main/LICENSE). For questions, remarks, collaboration, or anything in that regard, please contact me at <cmhionis@gmail.com>!