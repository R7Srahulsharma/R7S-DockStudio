# How to use R7S DockStudio

## One protein and one ligand
1. Start the local server and open http://127.0.0.1:8765.
2. New docking: name the project; upload a protein PDB, prepared PDBQT, or single-model mmCIF. Upload one ligand (PDBQT, SDF, MOL, MOL2 or PDB), or enter SMILES/InChI.
3. For PDB ligands, the PDB ligand chemistry panel opens automatically. The best option is the exact chemically authoritative SMILES for that molecule: it recovers and checks bond orders against the PDB connectivity and checks specified stereochemistry. Click Inspect PDB chemistry to see formula, formal charge, method and isomeric SMILES. With a fully explicit-hydrogen 3D PDB and declared charge, coordinate-based inference is available, requires review and confirmation, and may fail. Never select an approximate SMILES from a different compound just to force docking. Heavy-atom-only PDB without a reliable template is rejected rather than assigning arbitrary chemistry.
4. Pick Vina, AD4 or both; start with Quick. Standard, Advanced and Research increase search effort but do not guarantee accuracy. Select automatic pocket screening, native-site strategy, geometric candidates, or a manually matched grid.
5. Start docking and monitor the execution log. Calculations run on your device. Preparation logs and raw outputs are preserved. Complete or cancel the job before closing the server.
6. Select an engine and ranked pose in Analysis studio. Inspect coordinates, box, native ligand overlay where available, residue contacts, hydrogen-bond geometric candidates and scientific diagnostics.
7. For AD4, Native results shows the original DLG, GLG, map files and complete best/selected-attempt ZIP with hashes, all recovered run records and charts. Vina and AD4 have distinct score functions; rank independently.
8. Research files supports individual downloads and full project ZIP. PDB complex export is not an MD topology.

## Reference redocking
Use Scientific validation & native output to supply an authoritative native ligand file in original crystal coordinates, or exact SMILES of a unique extracted native group. Confirm its identity and coordinate frame. The app runs a separate known-site control and reports fixed-frame RMSD, not experimental affinity. No supplied reliable reference means no redocking metric. Optional PLIP requires the installed external command.

## Compare with manual docking
Use the same reviewed protein and ligand PDBQT, engine version/scoring, grid location/dimensions, seed and search settings. Inspect all native outputs and repeatability. Best sampled score is not a guarantee of global or biological accuracy.

## Storage and privacy
All projects are stored in ~/DockStudioProjects by default, outside the app source folder. You can override this by setting DOCKSTUDIO_DATA before launching. Move projects to Trash/restore/purge from Projects. Always archive needed results before clearing storage. Never publish private projects, real molecular inputs, logs or secrets to public source control.
