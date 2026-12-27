# Validation record — 0.1.0-alpha

Development environment: Linux x86-64, Python 3.12, CPU. Vina Python 1.2.7, AutoDock 4.2.6 and AutoGrid 4.2.6 (Debian 4.2.6-9), Meeko 0.7.1, RDKit 2025.9.6, P2Rank 2.5.1, Java 21. These dependencies were obtained separately from their upstream packages; none are included in the source archive.

## Executed tests

| Test | Outcome |
| --- | --- |
| Grid interval conversion, dynamic atom maps, Vina and AD4 parsers, AD4 cluster parser, score failure, coordinate contact geometry, settings, HTTP safeguards and ZIP creation | 9 unit tests passed; opt-in native integration test also passed (10 total) |
| Vina preparation and two-region geometry screening | Passed; actual Vina output, three recovered poses across runs |
| Native dual-engine manual box | Passed; real Vina output, AutoGrid maps + GLG/GPF/FLD/XYZ and AutoDock DPF/DLG, three AD4 poses |
| Dual-engine adaptive multi-pocket screening + refinement | Passed; 2 candidates and 2 refinements per engine; P2Rank ran but returned zero filtered candidates, so the documented geometric fallback was used |
| ML-positive search | Passed; P2Rank predicted two retained sites on the 1a82a P2Rank distribution test structure, and Vina docked both |
| Browser flow | Tested Chromium headless: upload, SMILES input, dual engines, job progress, results, engine switch, structure API, ZIP download, dark/light toggle; no JS errors in run |

### Native smoke-test inputs

- Protein: ubiquitin structure 1UBI, obtained from the ProDy package's test data (`pdb1ubi.pdb`).
- Ligand: benzamide, input SMILES `NC(=O)c1ccccc1`; arbitrary simple molecule for execution testing, not claimed to be an experimentally known ligand of ubiquitin.
- Manual grid centre (33.562, 34.935, 13.671) Å; box 18 × 18 × 18 Å. AD4: 48 intervals at 0.375 Å. Vina exhaustiveness 1, requested 3 poses; independent AutoDock4 LGA 3 runs, 10,000 evaluations per run, seed 42. Very low settings explicitly chosen to test mechanics quickly.
- Best sampled score in that test: Vina −4.395 kcal/mol; AD4 −3.38 kcal/mol. These numbers are engine-specific software test measurements, not experimental data or research conclusions.
- AutoGrid generated A, C, HD, N and OA affinity maps and e/d maps along with GLG, FLD and XYZ. AD4 DLG ended with "Successful Completion"; score and Ki extracted from actual logged records.

The optional separate example result archive contains a full generated project including source input, settings, prepared files and raw logs. It is an example output, not a benchmark of validated binding accuracy.

### Remaining validation

Do not use this alpha to claim quantitative binding accuracy. The test cases demonstrate functioning tools and file plumbing. Redocking to experimentally measured bound structures, calibrated ranking, known-pocket recovery, cross-platform installation, cofactors and metals, additional formats, receptor repair, diverse ligand states, flexible receptor docking, long-running cancellation, data integrity and production security are not comprehensively validated.

Browser design uses offline HTML/CSS/JS, not yet a packaged desktop installer. Coordinate view includes actual points, a C-alpha trace, and ligand bonds only where mapping is recovered. Chemical interaction classifiers, rigorous clustering across runs, automated native-ligand recognition, full redocking and publication-quality report export remain future work.

## Reproduce tests

See README. The opt-in test requires a reviewed single-model protein. The default tests do not need molecular data or native binaries.
