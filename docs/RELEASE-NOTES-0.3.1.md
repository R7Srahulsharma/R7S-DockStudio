# R7S DockStudio v0.3.1-alpha — public release candidate

- New visible PDB ligand chemistry panel and local Inspect PDB endpoint. Authoritative SMILES template is preferred; full graph/element/bond count/formal state and specified stereo are checked. Coordinate-only inference is limited to explicitly hydrogenated 3D molecules with declared net formal charge and explicit user review. Heavy-atom-only PDB without a template is not silently converted. Exact PDB input fault in the user's prior local project has not yet been diagnosed; inspect its error logs if needed.
- Server validates PDB chemistry before queuing a new job, and saves a chemistry JSON report on successful preparation. Prepared PDBQT route is unchanged.
- Fresh isolated Ubuntu 24.04/WSL install instructions and optional portable AD4 setup. No new required Python dependencies. Existing installations use install-update.py and preserve .venv, tools, launcher, and data.
- Public README, concise user guide, landing page, CI and citation metadata. No previous screenshots, user projects, credentials or dependency binaries shipped.
- v0.3.0 native-output audit, DLG/GLG exports, reference redocking, optional PLIP, diagnostics, and visualization retained.
- Research alpha. 29 offline tests passed; 4 real RDKit/Meeko chemistry tests were skipped in the current build executor (those dependencies unavailable). CI/local execution must verify actual conversion, full engine docking, reference redocking, and visual experience. Actual prior native DLG byte-preservation remains tested in the v0.3.0 record. See docs/INSTALLATION.md and docs/USER-GUIDE.md.

- Project owner approved the MIT License; included LICENSE and separate upstream-dependency notice.
