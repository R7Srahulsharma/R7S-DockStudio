# v0.3.0-alpha verification

- Python unittest upgrade suite: 25 passed.
- Node viewer test: seven modes × full/preview passed in mocked 2D context.
- Node scientific chart test: histogram, run-energy scatter and empty-state checks passed in mocked 2D context.
- Node syntax checks for all three JS files and Python compile checks passed.
- Reopened genuine AutoDock4.2.6/AutoGrid4.2.6 sample from the earlier native docking test and ran the new native integrity API/ZIP. All 3 GA runs, 3 ranked runs and cluster population 3 recovered. 15 required files found, completion markers present, all archived required file bytes matched. Original DLG SHA-256: 485ac6fc0835c891fb1a6e404e6aca551c503b8881f12cecbc6d70b85d73f9d5.
- This is an archived run, not a fresh native engine execution. Native tools, RDKit/Meeko and PLIP were not installed in this executor; fresh full-output AD4, reference redocking, symmetry path and PLIP integration need testing on the local installation. No full browser/performance verification in this executor.
- Test new release on a small known crystallographic target first; compare directly to native AutoDock4 with identical DPF/GPF, inspect all run energies, and independently validate pose recovery and ligand/receptor chemical states. For the user's 6ESM/Curcumin_3OH and 2RAM/Curcumin_3OH projects, compare matching engines, prepared inputs, box, scoring and seeds. The query molecule may be different from the reference and must not be evaluated with reference RMSD.
