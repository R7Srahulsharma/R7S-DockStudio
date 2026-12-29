# R7S DockStudio

Local-first molecular docking and structure analysis for computational chemistry, structural bioinformatics and drug-discovery research.

**Version 0.3.2-alpha · MIT License · Developer and project owner: Rahul Sharma**

R7S DockStudio automates preparation, binding-site discovery, native-engine docking, comparative analysis and reproducible research exports. It runs on your computer. No remote compute service, subscription, or API key is required.

> **Research alpha:** not an experimentally validated affinity predictor. Use reviewed molecular input chemistry and verify all results independently. The original AutoDock engines are separate dependencies; this independent project is not affiliated with or endorsed by their developers.

## Quick start

Supported target: Ubuntu 24.04 (x86-64), including Windows 10/11 with WSL2, Python 3.12. Other systems are not yet tested.

1. Download the release ZIP or clone the repository. Extract/copy the source into a clean directory in your Linux home.
2. In Ubuntu:

   ```bash
   sudo apt update
   sudo apt install -y python3 python3-venv wget ca-certificates git
   cd ~/R7S-DockStudio
   bash install-wsl.sh --with-ad4
   bash start-local.sh
   ```

   The installer builds an isolated .venv. The optional --with-ad4 flag downloads and extracts the Ubuntu AutoDock4 and AutoGrid4 binaries locally when they are not already installed. Core Vina-only setup: bash install-wsl.sh. Initial setup needs Internet.
3. In your normal browser open **http://127.0.0.1:8765**. Keep the terminal running and check **Settings → Local engine diagnostics**.
4. Upload one receptor and one ligand, choose engine and calculation mode, start docking, and inspect **Analysis studio** and **Research files**.

See [installation for new users](docs/INSTALLATION.md), [how to use DockStudio](docs/USER-GUIDE.md), [release notes](RELEASE-NOTES.md), and [scientific pilot validation](docs/R7S-DockStudio-Scientific-Pilot-Validation.md) and [earlier software validation](docs/VALIDATION-0.3.0.md).

## Preliminary scientific validation

The revised receptor-repair pilot used two experimental complexes (3ERT and 2VCI), two native engines, known-site and blind modes, and three seeds per mode. All 24 repeated case-seed evaluations recovered the crystal pose at rank one within 2.0 Å (mean 1.236 Å). Eight prepared-receptor hashes and eight selected native score comparisons matched; four selected AD4 attempts recovered 80/80 runs with required native files present. Fresh preparation passed for all three pilot structures (including 1IEP); 26 terminal-repair regression tests passed in the maintainer's validation. These results do **not** represent 24 independent complexes or validate affinity. Previous preparation and pose-recovery failures are retained in the [full scientific report](docs/R7S-DockStudio-Scientific-Pilot-Validation.md).

The maintainer also completed a separate clean WSL2 installation and the native dual-engine execution smoke test. See [release package checks](docs/RELEASE-PACKAGE-CHECKS.md).

## Research functions

- Native AutoDock Vina and AutoDock4/AutoGrid4, with independent scoring. Vina Python backend supported.
- Receptor PDB, PDBQT and single-model mmCIF. Conservative preparation, reviewed chain selection, hetero-group handling, structural repair fallback and preparation diagnostics. For a narrow verified N-only C-terminal fragment case, the workflow can remove the incomplete fragment, repair side chains, model OXT and verify retained coordinates and parameters. Ambiguous backbone deficiencies require review.
- Ligand PDBQT, SDF, MOL, MOL2, PDB, SMILES or InChI. PDB chemistry preview requires an authoritative template SMILES or explicitly hydrogenated 3D input plus reviewed inferred chemistry. PDBQT input retained unchanged.
- Automated bounded multi-pocket search (P2Rank when available; labelled geometric fallback), native-site and manual-grid modes.
- Quick, Standard, Advanced, Research and Custom modes; independent seeds and repeatability statistics.
- Selected-pose molecular explorer, appearance controls, grid coordinates and geometric hydrogen-bond candidates; optional local PLIP on best complex.
- Native DLG integrity audit, whole or selected-attempt downloads, clustering and energy components; original logs and map files never rewritten.
- Independent known-site reference redocking when a reviewed crystallographic ligand is provided; fixed-frame RMSD.
- PDB complex and SDF export when chemical mapping is recovered. Original settings and inputs are retained in each local project.

## Scientific limitations

A docking score estimates a model-based interaction score, not experimental affinity. More negative values do not establish biological activity. Screening is bounded, not exhaustive blind docking. Vina and AD4 scores must not be combined as calibrated affinities. Protein missing loops, pH-specific states, flexible receptors, metal-specific parameterization, solvent, tautomer screening, and MD topology generation require separate review/workflows. Reference redocking requires correct chemistry and original coordinates. Optional PLIP and new PDB conversion paths still need end-to-end benchmarking on real targets.

The application listens only on loopback. **Do not expose port 8765 publicly**: the local server has no multi-user authentication or isolation. Project data defaults to ~/DockStudioProjects. One local job at a time; no resume for interrupted jobs. No research files, personal access tokens, dependency binaries, or virtual environments are shipped.

## Citation and scientific dependencies

Use CITATION.cff to cite this software and separately cite the scientific libraries and engines you use.

- [AutoDock4 / AutoGrid4](https://autodock.scripps.edu/)
- [AutoDock Vina](https://autodock-vina.readthedocs.io/)
- [Meeko](https://meeko.readthedocs.io/)
- [RDKit](https://www.rdkit.org/)
- [P2Rank](https://github.com/rdk/p2rank)
- [PDBFixer](https://github.com/openmm/pdbfixer)
- [OpenMM](https://openmm.org/)
- [PLIP](https://github.com/pharmai/plip) (optional)

External software and models retain their own licenses; no third-party binaries or models are bundled. See [licensing](LICENSING.md).

## Contributing and troubleshooting

Report problems with the smallest non-confidential reproducible example, app version, engine/version and exact error. Never upload proprietary structures, private research data, personal access tokens or machine-specific environment files to a public issue. Tests are in tests/ and CI is configured via GitHub Actions.

Planned: independent target benchmarks, richer WebGL structure visualization, batch screening and MD preparation support.
