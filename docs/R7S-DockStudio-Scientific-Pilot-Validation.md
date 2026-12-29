# R7S DockStudio: scientific pilot validation and receptor preparation update

**Project:** R7S DockStudio  
**Author / project maintainer:** Rahul Sharma  
**Date of record:** 29 December 2026  
**Status:** Research alpha; local terminal-repair patch installed and revised pilot completed. Validation report for repository review; v0.3.2-alpha publication is pending.

## Executive summary

A three-complex experimental pose-recovery pilot evaluated AutoDock Vina 1.2.7 and AutoDock 4.2.6 in known-site and blind modes using three seeds per mode. Under the protocols tested, all 36 final planned evaluations produced evaluable poses. Rank-1 recovery at the prespecified heavy-atom RMSD threshold of 2.0 Å or less was 34/36 (94.44%); top-five recovery was 35/36 (97.22%). These are repeat evaluations of three complexes, not 36 independent complexes.

The original expanded Vina preparation failed before docking for 3ERT and 2VCI (12 planned case-seed evaluations; no poses). A separately documented N-only terminal-fragment removal procedure allowed those cases to run. Subsequent preparation development identified a missing terminal oxygen issue and introduced an explicit idealized OXT model and chemically restricted coordinate-name mapping. The final local patch passed 26 software regression tests and revalidation of previously generated native receptor files for both affected complexes. The patch was installed locally on 29 December 2026 and passed fresh preparation tests on 1IEP, 3ERT and 2VCI. The revised OXT-completed two-complex docking pilot then achieved 24/24 rank-1 and top-five pose recoveries (100% at RMSD ≤ 2.0 Å), with mean rank-1 RMSD 1.236 Å. All eight prepared receptor file hashes matched their recorded hashes; all eight selected native score comparisons had zero score delta. All four selected AD4 attempts contained the required native files and recovered 20/20 runs each. These are retrospective pilot and selected-output checks, not comprehensive independent validation. No public release or affinity accuracy claim is made by this report.

## 1. Scope and method

- Engines: native Vina Python API (1.2.7); AutoGrid4 + AutoDock4 command-line executables (4.2.6).
- Supporting dependencies reported in the user environment include RDKit 2025.9.6, Meeko 0.7.1, P2Rank 2.5.1, OpenMM 8.4.0 and PDBFixer 1.12.0.
- Three public experimental protein–ligand complexes: 1IEP (Abl kinase, STI A:201), 3ERT (estrogen receptor alpha, OHT A:600), 2VCI (HSP90, 2GJ A:1225). Original experimental files and exact crystal ligand SDF coordinates were retained; the protein-only receptor used chain A.
- Existing waters, ions and other nonprotein groups were excluded for this restricted pilot; ligand chemical state was the neutral deposited state used in the pilot. Alternate positions were selected per residue by mean occupancy, with alphabetical tie breaking where needed. These are protocol decisions, not universally appropriate preparation defaults.
- Known-site boxes used crystal ligand coordinate information. Blind search used five candidate boxes, with P2Rank candidates and fallback search regions; the crystal ligand coordinates were not used to place the blind search boxes.
- Seeds: 42, 104771, 209500. One generated query conformer; crystal geometry retained separately for evaluation. Vina exhaustiveness 32; AutoDock4 genetic algorithm 20 runs per search, 2.5 million evaluations. No refinement in this pilot. Vina requested ten modes; recovered pose counts can differ. AutoDock4 retained native runs.
- Evaluation: symmetry-aware heavy-atom RMSD in the fixed crystallographic frame (RDKit CalcRMS, match cap 100,000); no fitting or alignment of the predictions to the crystal ligand. Rank-1 and top-five hit threshold: RMSD ≤ 2.0 Å. Failed/missing evaluations are counted in the denominator within each protocol.
- CPU setting: 2 for the original Vina and 1IEP AD4 pilot; 1 for expanded AD4 after laptop heating and for all revised pilot jobs. Runtime is wall-clock per whole job, not per seed; meaningful performance comparison would require matched resource and thermal conditions.
- Evidence: user-supplied benchmark outputs, native audit and replay logs, and terminal-repair test reports. This report does not independently reproduce or verify every underlying file.

## 2. Native engine and reproducibility checks

| Verification | Outcome |
|---|---|
| Selected native docking score agreement | 5/5 existing projects matched their selected native attempt exactly; delta 0.0 kcal/mol |
| Vina native replay | Ten original and ten replay scores matched exactly for one selected attempt; maximum difference 0.0 kcal/mol |
| AutoDock4 native replay | Ten original and ten replay scores matched exactly for one selected attempt; maximum difference 0.0 kcal/mol |
| AutoDock4 selected output integrity | 14 required native files verified; 10/10 requested runs recovered; no integrity warnings in the reported audit |

These checks test native score reporting, selected-attempt reproducibility and output completeness, not affinity prediction or universal docking accuracy. Engine-specific scores are not interchangeable measures of experimental binding free energy.

## 3. Experimental pose recovery — original / terminal-trimmed pilot

| Engine | Known-site rank 1 | Blind rank 1 | Total rank 1 | Total top 5 | Mean rank-1 RMSD (Å) |
|---|---:|---:|---:|---:|---:|
| Vina | 9/9 (100%) | 9/9 (100%) | 18/18 (100%) | 18/18 (100%) | 1.059 |
| AutoDock4 | 8/9 (88.89%) | 8/9 (88.89%) | 16/18 (88.89%) | 17/18 (94.44%) | 2.052 |
| Combined | 17/18 (94.44%) | 17/18 (94.44%) | 34/36 (94.44%) | 35/36 (97.22%) | — |

### Mean rank-1 RMSD by complex and mode (Å)

| PDB | Vina known-site | Vina blind | AD4 known-site | AD4 blind |
|---|---:|---:|---:|---:|
| 1IEP | 0.868 | 0.889 | 1.691 | 4.884 |
| 3ERT | 1.259 | 1.277 | 1.422 | 1.465 |
| 2VCI | 1.052 | 1.012 | 1.702 | 1.148 |

### Per-seed rank-1 and top-five values

Columns list rank-1 RMSD / minimum RMSD among the top five (Å). Values are rounded as printed by the toolkit.

| PDB | Engine | Mode | Seed 42 | Seed 104771 | Seed 209500 |
|---|---|---|---:|---:|---:|
| 1IEP | Vina | Known | 0.853 / 0.853 | 0.864 / 0.864 | 0.887 / 0.887 |
| 1IEP | Vina | Blind | 0.924 / 0.924 | 0.846 / 0.846 | 0.897 / 0.897 |
| 1IEP | AD4 | Known | 1.564 / 1.564 | 1.621 / 1.621 | 1.889 / 1.889 |
| 1IEP | AD4 | Blind | 1.523 / 1.523 | 1.631 / 1.631 | **11.499 / 2.022** |
| 3ERT | Vina | Known | 1.250 / 1.250 | 1.266 / 1.085 | 1.260 / 1.235 |
| 3ERT | Vina | Blind | 1.276 / 1.276 | 1.276 / 1.276 | 1.279 / 1.279 |
| 3ERT | AD4 | Known | 1.381 / 1.071 | 1.461 / 1.271 | 1.425 / 1.409 |
| 3ERT | AD4 | Blind | 1.412 / 1.317 | 1.490 / 1.136 | 1.493 / 1.148 |
| 2VCI | Vina | Known | 1.046 / 0.942 | 1.074 / 1.074 | 1.035 / 1.035 |
| 2VCI | Vina | Blind | 0.947 / 0.946 | 1.048 / 0.947 | 1.040 / 0.862 |
| 2VCI | AD4 | Known | 1.922 / 1.109 | 1.180 / 1.116 | **2.003 / 1.097** |
| 2VCI | AD4 | Blind | 1.185 / 1.185 | 1.130 / 1.130 | 1.129 / 1.095 |

The 1IEP AD4 blind seed 209500 yielded no pose within 2.0 Å among all 100 mapped poses; the closest was rank 3 at 2.022 Å. The 2VCI AD4 known-site seed 209500 narrowly failed rank 1 at 2.003 Å but recovered a 1.097 Å pose among the top five. Neither failure is removed or rounded into a success.

## 4. Original failure and development chronology

1. The original 3ERT and 2VCI expanded Vina inputs failed at receptor preparation: both last residues contained only N (3ERT PRO A:552; 2VCI LYS A:224). All four whole jobs failed quickly (12 planned case-seed rows, zero evaluable). No docking accuracy conclusion was possible on those outputs.
2. A conservative, separately recorded N-only terminal-fragment removal allowed the expanded docking runs in Section 3. For 3ERT 1,931 original atom records were retained; for 2VCI 1,631 were retained. PDBFixer added 34 and 4 missing side-chain heavy atoms, respectively.
3. Subsequent isolated preparation tests found that the corresponding trimmed preparation workflow did not include the newly required identifiable terminal oxygen OXT. The older pilot must not be presented as validation of the new OXT-completed chemistry.
4. An attempted PDBFixer OXT reconstruction was rejected for C–OXT distances of 1.631 Å and 1.611 Å. The replacement method used the observed CA–C–O plane, fixed observed anchors and an idealized 1.25 Å external-bisector C–OXT position. OXT is modeled, not experimentally observed. It is checked for local bond geometry and severe nonbonded contacts.
5. Meeko reassigned chemically related names: terminal O/OXT (both complexes), plus LEU A:306 CD1/CD2 (3ERT). The revised QC accepts only those explicitly supported reciprocal pair mappings, requires whole-prepared-heavy-atom coordinate agreement, and checks equivalent native PDBQT parameters. It does not align coordinates or permit arbitrary atom remapping.
6. Candidate V5: 26/26 regression tests passed; revalidation of existing native V3 receptor outputs passed for both proteins; verified local installation. A new preparation-only test of the installed module passed for all three proteins; 1IEP required no terminal correction.
7. The revised pilot reran 3ERT and 2VCI from their untrimmed protein-only inputs using both engines and both modes, with the original seeds and one CPU thread. All 24 planned rows were evaluable and recovered the correct pose at rank one. Preparation reports and the actual prepared PDBQT SHA-256 values confirmed the revised repair was applied in each of the eight jobs. See Sections 6–7.

## 5. Revised receptor structural QC and fresh installed preparation

| Measure | 3ERT | 2VCI |
|---|---:|---:|
| Retained experimental heavy atoms | 1,931 | 1,631 |
| Maximum retained coordinate deviation (Å), after verified name mapping | 0.000 | 0.000 |
| Maximum prepared heavy-atom deviation in Meeko PDB and PDBQT (Å) | 0.000 | 0.000 |
| Modeled C–OXT (Å) | 1.250255 | 1.249959 |
| O / OXT native PDBQT atom types | OA / OA | OA / OA |
| O / OXT native partial charges (e) | −0.531 / −0.532 | −0.538 / −0.538 |
| New terminal residue partial charge sum (e) | −1.000 | −2.000 |
| Result | Passed revalidation, fresh preparation and docking-job QC | Passed revalidation, fresh preparation and docking-job QC |

Coordinates are compared at the precision of the generated files, and zero measured deviation does not establish full physical correctness. The revised terminal model assumes ionized carboxylate chemistry; biological relevance and protonation remain subject to review. The initial V5 revalidation reused previously generated native files. Subsequent fresh preparation of the installed module passed for 1IEP, 3ERT and 2VCI, and the ensuing revised docking jobs independently generated matching prepared receptor files. The direct-name coordinate differences for O/OXT and LEU CD1/CD2 are reciprocal name exchanges, not physical atom displacement within the verified mapping. Reconstructed positions are not experimental observations.

## 6. Experimental pose recovery — revised OXT-completed pilot

The revised protocol concerns the two structures that previously failed automatic preparation: 3ERT and 2VCI. The earlier 1IEP results are retained separately; 1IEP preparation passed the fresh smoke test but its docking was not rerun under the installed patch.

| Complex | Engine | Known-site rank 1 | Blind rank 1 | Total rank 1 | Total top 5 | Mean rank-1 RMSD (Å) | Combined job wall time (s) |
|---|---|---:|---:|---:|---:|---:|---:|
| 3ERT | Vina | 3/3 | 3/3 | 6/6 | 6/6 | 1.268 | 3206.0 |
| 2VCI | Vina | 3/3 | 3/3 | 6/6 | 6/6 | 1.006 | 5283.4 |
| 3ERT | AD4 | 3/3 | 3/3 | 6/6 | 6/6 | 1.489 | 4531.5 |
| 2VCI | AD4 | 3/3 | 3/3 | 6/6 | 6/6 | 1.182 | 5731.1 |
| **Combined** | Both | **12/12** | **12/12** | **24/24** | **24/24** | **1.236** | **18752.0** |

Vina mean RMSD: 1.137 Å (12/12). AD4 mean RMSD: 1.335 Å (12/12). All rank-1 RMSDs were between 0.947 Å and 1.761 Å. The combined reported wall time was 5 h 12 min 32 s (eight whole jobs; not summed repeatedly for each seed).

### Revised per-seed results

Cells give rank-1 score (kcal/mol) / rank-1 RMSD (Å) / minimum top-five RMSD (Å), as reported. Every row below represents three evaluable case-seed pairs. All 24 top-five comparisons were fully mapped.

| PDB | Engine | Mode | Seed 42 | Seed 104771 | Seed 209500 |
|---|---|---|---:|---:|---:|
| 3ERT | Vina | Known | −9.657 / 1.250 / 1.250 | −9.675 / 1.266 / 1.085 | −9.682 / 1.260 / 1.235 |
| 3ERT | Vina | Blind | −9.663 / 1.276 / 1.276 | −9.648 / 1.276 / 1.276 | −9.637 / 1.279 / 1.279 |
| 2VCI | Vina | Known | −9.510 / 1.046 / 0.942 | −9.522 / 1.074 / 1.074 | −9.509 / 1.035 / 1.035 |
| 2VCI | Vina | Blind | −9.577 / 0.947 / 0.946 | −9.559 / 0.947 / 0.947 | −9.533 / 0.989 / 0.989 |
| 3ERT | AD4 | Known | −10.38 / 1.761 / 1.307 | −10.32 / 1.436 / 1.232 | −10.29 / 1.356 / 1.328 |
| 3ERT | AD4 | Blind | −10.32 / 1.555 / 1.216 | −10.28 / 1.442 / 1.256 | −10.22 / 1.385 / 1.184 |
| 2VCI | AD4 | Known | −9.48 / 1.200 / 1.071 | −9.42 / 1.224 / 1.155 | −9.31 / 1.163 / 1.163 |
| 2VCI | AD4 | Blind | −9.40 / 1.165 / 1.098 | −9.18 / 1.194 / 1.194 | −8.95 / 1.144 / 1.144 |

The first P2Rank candidate center in each revised blind job was within 4 Å of the reference center (two independent complexes; five total search regions per job, two P2Rank candidates). The 3ERT Vina values matched the earlier trimmed results at the reported precision; 2VCI Vina and both AD4 case results included changes. This does not establish that the repair improves accuracy generally. All previous failures remain in Section 3/4.

## 7. Revised preparation and native output audits

The actual receptor PDBQT hashes were recomputed on the user's machine and checked against their preparation reports. For each structure the same file hash occurred in Vina known-site, Vina blind, AD4 known-site and AD4 blind (8/8 verified).

| PDB | SHA-256 of prepared receptor (four matching jobs each) |
|---|---|
| 3ERT | `ec5cd43cae3be7e467f00167e4e79f9153b1b20f3005a72cdb62057d75025531` |
| 2VCI | `f6901579ccbff3ae0d2a96cbf2c4b87c94a8b25985c01c86742398d290a8ac5c` |

The native audits compare the selected attempt's raw best score against the application-reported best score; they do not audit every seed or attempt and are not fresh replays.

| Engine | PDB | Mode | Reported / raw best (kcal/mol) | Delta | Scores recovered in selected attempt | Required AD4 native files | AD4 requested / recovered runs |
|---|---|---|---:|---:|---:|---:|---:|
| Vina | 3ERT | Known | −9.682 / −9.682 | 0.0 | 10 | N/A | N/A |
| Vina | 3ERT | Blind | −9.663 / −9.663 | 0.0 | 10 | N/A | N/A |
| Vina | 2VCI | Known | −9.522 / −9.522 | 0.0 | 10 | N/A | N/A |
| Vina | 2VCI | Blind | −9.577 / −9.577 | 0.0 | 10 | N/A | N/A |
| AD4 | 3ERT | Known | −10.38 / −10.38 | 0.0 | 20 | 15 | 20 / 20 |
| AD4 | 3ERT | Blind | −10.32 / −10.32 | 0.0 | 20 | 15 | 20 / 20 |
| AD4 | 2VCI | Known | −9.48 / −9.48 | 0.0 | 20 | 16 | 20 / 20 |
| AD4 | 2VCI | Blind | −9.4 / −9.4 | 0.0 | 20 | 16 | 20 / 20 |

All 8 selected native score comparisons matched. All 4 selected AD4 output audits reported `verified_complete` with no AD4 warnings, 62 required-file instances in total and 80/80 requested runs recovered across those selected attempts.

### Selected native output hashes reported by the audits

| Engine | PDB | Mode | SHA-256 |
|---|---|---|---|
| Vina | 3ERT | Known | `1379e560a905d18ebbe67d1f753147e2071678f3218876bc38f04dff3d275da2` |
| Vina | 3ERT | Blind | `45f823f0c5099e725d3e9e32ed9e674b27619254d7008287de8eea0c0adfa838` |
| Vina | 2VCI | Known | `7dec45c2338ae4a68927dc6ede7be03d33a520e06f40889ff2d3b542b520f619` |
| Vina | 2VCI | Blind | `9cf9b655459b47102a0b30a35d616b555c92036fbd69a361f4afe6c470e01a82` |
| AD4 | 3ERT | Known | `959c4bfc36fc726394d17769ce245a33d33c188e2f355ba93448270b817a23e8` |
| AD4 | 3ERT | Blind | `00f1e7336f27dc432767526fc18ed0d5626e5a4ae6c3246d669b2ce9b7ca673b` |
| AD4 | 2VCI | Known | `6973205372a940687e74521b61ffc0a5fd0a0646d3a265c4426133879ed1d21f` |
| AD4 | 2VCI | Blind | `ec60760858e305624084369f4484999423b292e42a28f839800a199525ff9bc8` |

## 8. Reproducibility evidence to retain

The user's WSL records contain the initial 1IEP pilot, original failed expanded Vina outputs, separate terminal-trimmed expanded runs, native audit and replay reports, isolated candidate directories and reports, a backup of the pre-patch preparation module, fresh installed-module preparation reports, and the four revised benchmark directories, including their native audit files. Preserve the original inputs, manifests, parameters, seeds, raw outputs, generated terminal models, software versions, hashes, and failures. No private machine-specific paths or unrelated thesis data need to appear in a public release.

Local installation record as reported:

- Candidate preparation SHA-256: `da247f1409ef24747bf4443e1e3f1182414f53beb5879203a4da2710f865ec0e`
- Installed terminal helper SHA-256: `c3c2944a7713b73b1b53f883b3d1c1c40b6d572d9efaea450cd25ee5e186268d`
- At installation: synthetic regression exit 0; prior-output recheck exit 0; fresh preparation not yet performed; status installed_local_patch. Subsequent fresh preparation passed 3/3, all revised docking jobs completed and 8/8 receptor hash checks matched. The exact source hashes above identify the two installed patch modules, not a complete release archive.

## 9. Limitations and release recommendations

- This is a small, retrospective pilot after a preparation fix. Repeated seeds cannot substitute for independent targets; these numbers must not be marketed as universal accuracy.
- The older pilot used the original or terminal-trimmed protocols; the revised pilot is a separate two-complex validation of the explicitly OXT-completed protocol. Do not pool repeat evaluations across protocol versions as additional independent complexes. The 1IEP control was prepared but not redocked with the installed patch.
- Redocking of holo-derived receptor structures does not establish prospective performance on apo proteins, novel binding pockets, difficult targets, metals, cofactors, alternate states or covalent ligands.
- P2Rank training-set overlap and external held-out performance were not established. Candidate-center proximity is not the same metric as pose recovery.
- Docking scores do not directly validate experimental affinity, binding free energy, clinical activity, or superiority over AutoDock itself.
- Expand to a prospectively defined, diverse independent benchmark with transparent inclusion criteria, failure denominators, pose and pocket recovery metrics, reproducibility and resource measurements. Affinity correlation and virtual screening enrichment require separately designed benchmarks.
- Future release: document the narrow terminal handling policy and modeled atoms; preserve original coordinates and native files; maintain conservative rejection of ambiguous backbone gaps and chemistry. Add tested cancellation/resume and resource controls as separate engineering work, not as features already validated here.

**Recommended public statement:** R7S DockStudio is an open-source scientific docking workflow automation platform using native AutoDock engines. A preliminary three-complex pilot and a revised two-complex receptor-repair pilot demonstrated experimental pose recovery under defined test conditions. In the revised pilot, 24/24 repeated case-seed evaluations recovered the crystal pose at rank one within 2 Å (mean RMSD 1.236 Å). Preparation failures, corrections and limitations are reported transparently. The platform is not claimed to be more accurate than native AutoDock.

**Release gate:** The local scientific pilot and selected native output audits are complete. Packaging, reviewing the exact updated source tree, a clean-install smoke test and public release are separate tasks. This report records results supplied by the maintainer; the original native files have not been independently inspected in this workspace.

---
