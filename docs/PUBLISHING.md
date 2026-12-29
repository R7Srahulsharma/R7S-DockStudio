# Release and publication checklist

1. The project owner approved the MIT License; retain the included LICENSE and do not overwrite it with a new template.
2. Verify the clean install, release version and PDB ligand inspection locally. Confirm the CI tests succeed; do not describe alpha results as clinically or experimentally validated.
3. Update the existing R7S-DockStudio GitHub repository under your account (not the portfolio). Preserve the commit history and existing public assets. Use the clean source release, not the working WSL folder. Never upload .venv, tools/, backups/, DockStudioProjects/, real research inputs/outputs, credentials or access tokens.
4. Upload all source files/folders, including hidden .github/ and .gitignore, through Git or GitHub Desktop. For web upload, ensure subdirectories are preserved and add hidden files if omitted. Do not upload only the ZIP; the repository should expose the README and code.
5. Create release tag v0.3.2-alpha as a pre-release. Attach the clean source ZIP as an asset if desired. Include the release notes and exact limitations.
6. Set repository description: Local-first molecular docking and binding-site analysis using native AutoDock Vina and AutoDock4.
7. Suggested topics: molecular-docking, autodock-vina, autodock4, drug-discovery, computational-chemistry, structural-bioinformatics, cheminformatics, rdkit, p2rank.
8. Optional: GitHub Pages → Deploy from a branch → main → /docs. The landing page is documentation only, not a hosted Python application. Visitors install locally. Use the normal GitHub URL without tracking parameters.
9. Keep the source in GitHub; publish a new tag and release ZIP on subsequent updates. Cite R7S DockStudio with CITATION.cff, and upstream engines separately.
