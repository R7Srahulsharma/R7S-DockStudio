# v0.3.2-alpha release package checks

Prepared from the maintainer's uploaded source archive of the patched v0.3.1-alpha installation. Recovered the approved MIT license, licensing notice, CI configuration, fresh installer, portable launcher and updater from the saved public v0.3.1-alpha release archive. The updater was versioned and its metadata/install-script inclusion extended. Existing local launchers, environments, tools and projects are preserved. The frontend version and API version were updated; scientific source modules other than the two version literals in server.py are unchanged from the uploaded source.

## Verified scientific implementation fingerprints

- `dockstudio/prepare.py`: `da247f1409ef24747bf4443e1e3f1182414f53beb5879203a4da2710f865ec0e`
- `dockstudio/terminal_repair.py`: `c3c2944a7713b73b1b53f883b3d1c1c40b6d572d9efaea450cd25ee5e186268d`

The two actual source file hashes matched the maintainer's previously validated installation. The [scientific report](R7S-DockStudio-Scientific-Pilot-Validation.md) records the maintainer's test and docking results. [Machine-readable revised pilot rows](benchmark-revised-pose-results.csv) are transcriptions from terminal CSVs, not raw benchmark files. Runtime is the whole-job wall time repeated on each seed row; count once per case/engine/mode.

## Executed in the release-build workspace

| Check | Result |
|---|---|
| Python unittest modules (interactions, management, ligand, protocol, scientific, terminal repair, worker) | 59 tests total: 55 passed, 4 skipped (RDKit unavailable) |
| Terminal repair subset (included above) | 26/26 passed |
| Python compilation | All Python source compiled |
| Bash syntax | All three shell scripts passed |
| JavaScript syntax | Three application JS files passed |
| Viewer and scientific chart JS tests | Both passed |
| FastAPI homepage and system version smoke | HTTP 200; v0.3.2-alpha verified |
| Update installer on disposable existing-source copy | Passed; backup, unchanged existing launcher, virtual-environment/tool/project sentinels and updated files verified |

## Maintainer's fresh target-platform installation — 29 December 2026

The maintainer extracted the release into a separate WSL2 Ubuntu directory, created a fresh virtual environment under Python 3.12.3, and installed the requirements and portable AD4 binaries. The following results were supplied by the maintainer:

| Check | Outcome |
|---|---|
| Fresh installer and dependency check | Passed; no broken requirements |
| Imports of Vina, RDKit, Meeko, OpenMM, PDBFixer and Gemmi | Passed |
| Portable AutoDock4 and AutoGrid4 | Both detected |
| Standard Python pytest suite | 68 passed, 1 opt-in native test skipped, 3 subtests passed |
| First opt-in native smoke attempt | Failed before docking because the Meeko CLI was not on PATH when launching the worker directly |
| Retest with the fresh virtual environment activated and portable AD4 path set | Both native engines passed the 1IEP execution/output smoke test (1 passed in 14.00 s) |
| Web server | Started on loopback port 8766 after port 8765 was found occupied |
| Browser check | Maintainer confirmed the clean installation works |

The native test is an execution and output-generation test, not an experimental affinity or pose accuracy benchmark. Both the failed attempt and successful retest are recorded; the release code was not changed to obtain the pass. P2Rank is optional and was not separately installed/tested in this fresh environment. This final archive adds documentation only to the tested archive; its application source and tests are byte-identical.

## Remaining release gates

GitHub CI and public publication remain pending. The build workspace itself lacked pytest and native scientific dependencies; the complete suite and opt-in native smoke were instead executed on the maintainer's clean target-platform install. The real revised docking pilot runs were performed on the maintainer's patched installation, not recreated in the release-build workspace. No universal accuracy, affinity validation or clinical performance claim is warranted.

The package includes public demonstration screenshots copied from the supplied source, not the user's thesis datasets or native docking outputs. Neither an installed virtual environment nor external engine binaries/models are bundled.
