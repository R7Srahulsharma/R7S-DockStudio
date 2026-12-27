"""Read original experimental PDB HELIX/SHEET annotations for display only."""
def secondary_structure(path):
    if path.suffix.lower() not in (".pdb", ".pdbqt"):
        return []
    out=[]
    for l in path.read_text(errors="replace").splitlines():
        try:
            if l.startswith("HELIX "):
                chain,end_chain=l[19:20].strip(),l[31:32].strip()
                start,end=int(l[21:25]),int(l[33:37])
                kind="helix"
            elif l.startswith("SHEET "):
                chain,end_chain=l[21:22].strip(),l[32:33].strip()
                start,end=int(l[22:26]),int(l[33:37])
                kind="sheet"
            else: continue
            if chain==end_chain and start<=end:
                out.append({"chain":chain,"start":start,"end":end,"kind":kind})
        except ValueError:
            continue
    return out
