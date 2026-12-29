# R7S DockStudio v0.3.2-alpha — release candidate

## Changes
- Conservative N-only incomplete C-terminal fragment repair, explicit modeled OXT and side-chain reconstruction where applicable. Preserve experimentally observed atom coordinates and audit the limited chemically equivalent atom-name exchanges. Reject ambiguous backbone/chemistry cases instead of silently deleting residues.
- Add 26 terminal-repair regression tests. Include the updated scientific pilot validation and the transcribed revised pose-result table.
- Restore public distribution files from v0.3.1-alpha (MIT LICENSE, upstream licensing notice, CI, fresh installer and portable launcher); version the update installer and preserve existing local launchers, dependencies and projects.
- Native docking, ligand preparation and analysis code is unchanged from the maintainer's validated source except for application version metadata.

## Validation
- Maintainer's local patched installation: 26/26 patch regression tests and 3/3 fresh receptor-preparation tests; all 24 revised two-complex repeated case-seed evaluations yielded rank-1 RMSD ≤ 2 Å (mean 1.236 Å); top-five 24/24. Eight receptor hashes checked, eight selected native score matches and four selected AD4 attempts verified complete (80/80 runs).
- Earlier failures and different preparation protocols are documented in [scientific pilot report](docs/R7S-DockStudio-Scientific-Pilot-Validation.md).
- See [release package checks](docs/RELEASE-PACKAGE-CHECKS.md) for build-executor verification. The maintainer subsequently completed a fresh Ubuntu/WSL installation: 68 standard tests passed and the separately invoked native dual-engine smoke test passed in 14 seconds after virtual-environment activation. GitHub CI and public publication remain pending. This is a research alpha, not a comprehensive independent benchmark or experimental affinity predictor.
- No new runtime dependencies; see [installation](docs/INSTALLATION.md).
- Previous release notes: [v0.3.1-alpha](docs/RELEASE-NOTES-0.3.1.md).
