# Installation for new users

## System requirements

- Recommended: Ubuntu 24.04 x86-64, native Linux or Windows 10/11 with WSL2, Python 3.12.
- Internet during initial installation; several GB of available disk space for dependencies, maps and project output.
- CPU-only operation is supported. More memory/threads may speed large jobs, subject to model and engine settings.
- No API key, account, or paid computation is required. No public hosting of the Python server.

## Windows users (fresh WSL installation only)
In Windows PowerShell as instructed by Microsoft's WSL setup guide:
```powershell
wsl --install -d Ubuntu-24.04
```
Follow the prompts and reboot if Windows requests it. If Ubuntu 24.04 is already installed, skip this step. Do not reinstall or remove an existing MD distribution.

Official instructions: https://learn.microsoft.com/windows/wsl/install

## Fresh install (Ubuntu terminal)

Download the published release ZIP and extract it, or use git clone once the repository is public. Copy the extracted source directory into the Linux home folder, e.g. ~/R7S-DockStudio. Avoid running intensive docking directly in /mnt/c.

```bash
sudo apt update
sudo apt install -y python3 python3-venv wget ca-certificates git
cd ~/R7S-DockStudio
bash install-wsl.sh --with-ad4
bash start-local.sh
```

The fresh installer expects Python 3.12, creates or reuses .venv inside the source folder, installs Core Vina/RDKit/Meeko/OpenMM/PDBFixer and app requirements, and runs pip check. It does not activate or change any Conda environment. The optional --with-ad4 flag downloads Ubuntu packages and extracts portable binaries under tools/ad4; it does not install them into system-wide paths. If you want Vina only, use bash install-wsl.sh (no flag). If a package is unavailable on your Ubuntu apt index, enable the official Ubuntu universe repository using your normal administrator procedure, or install AutoDock binaries independently from https://autodock.scripps.edu/download-autodock4/.

Open http://127.0.0.1:8765 in a normal browser on the same computer, not a public website. Keep the terminal running. Navigate to Settings and check the installed engines. Ctrl+C stops the server; complete or cancel active DockStudio jobs first. Do not stop unrelated GROMACS jobs.

## Optional P2Rank pocket prediction
Without P2Rank, the application still runs native and labelled geometric search. P2Rank 2.5.1 was previously tested with Java 21. Download the release from https://github.com/rdk/p2rank/releases/tag/2.5.1. You can install a Java runtime on a fresh machine using your normal system package manager (e.g. OpenJDK 21 headless) or use a separate local Java runtime under tools/java.

```bash
cd ~/R7S-DockStudio
mkdir -p tools
cd tools
wget -c https://github.com/rdk/p2rank/releases/download/2.5.1/p2rank_2.5.1.tar.gz
tar -xzf p2rank_2.5.1.tar.gz
cd ..
bash start-local.sh
```

The launcher adds tools/p2rank_2.5.1 and tools/ad4/usr/bin to the application PATH; if tools/java/bin/java exists, it is added only for this process. In Settings, P2Rank is ready when the prank executable is found. Optional PLIP can be independently installed following the PLIP project instructions; make its command available in DockStudio's PATH. No automatic PLIP installation.

## Update existing installation safely

1. Finish or cancel the DockStudio job. Stop the DockStudio server only (Ctrl+C).
2. Extract the new release somewhere outside the old installed directory.
3. Open the new folder and run:

```bash
python3 install-update.py "$HOME/R7S-DockStudio"
cd ~/R7S-DockStudio
bash start-local.sh
```

The updater backs up its changed source files (including the installation script), preserves .venv, local tools, existing launchers, and projects. No packages are installed by the update. Hard-refresh the browser. Use the fresh installer only for a missing or new .venv. New required packages may need an isolated .venv update if a future release documents one.

## Troubleshooting

- Port already in use: stop only the existing DockStudio server after confirming its process. Use ss -ltnp | grep ':8765' to identify the existing listener. Do not terminate other work.
- Missing engines: check Settings; launch start-local.sh rather than start.sh for locally extracted engines.
- PDB ligand: inspect the PDB ligand chemistry panel, provide the exact authoritative SMILES or use the all-atom charge/inference path. A PDB coordinate file alone may lack bond orders. Prefer SDF/MOL for reviewed chemistry or PDBQT prepared with the original tools.
- Receptor preparation fails: find prepared/receptor_preparation.log in Research files. Do not automatically delete unknown residues; inspect missing atoms, metal/cofactor chemistry or use a reviewed receptor PDBQT.
- If old assets remain, use Ctrl+F5.

## Release smoke-test checklist

On a clean Ubuntu 24.04 / Python 3.12 environment, install the release, check dependencies using `.venv/bin/python -m pip check`, start the app and verify v0.3.2-alpha in Settings. For development tests, install pytest and httpx into the dedicated app virtual environment, then run `.venv/bin/python -m pytest -q`. The opt-in native smoke test uses a reviewed public PDB input and is distinct from the completed pose-recovery pilot. To run it directly, activate the dedicated virtual environment before invoking pytest so the Meeko command-line tools are on PATH:

```bash
source .venv/bin/activate
export PATH="$PWD/tools/ad4/usr/bin:$PATH"
export DOCKSTUDIO_SMOKE_PROTEIN="/absolute/path/to/reviewed/protein.pdb"
python -m pytest tests/test_native_smoke.py -v -s
```

If another local instance already occupies port 8765, a separate test instance may be launched after activation using `python -m uvicorn dockstudio.server:app --host 127.0.0.1 --port 8766`. Set DOCKSTUDIO_DATA to a separate directory for the test instance. Keep the service on loopback. See [release package checks](RELEASE-PACKAGE-CHECKS.md) for the maintainer's successful fresh installation and smoke-test record.
