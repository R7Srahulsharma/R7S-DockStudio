"""Read-only structural diagnostics. No automatic deletion of suspect residues."""
from collections import defaultdict, Counter
from pathlib import Path
import re, math
from .science import atom_lines, atoms, digest
from .chemistry import METALS, PROTECTED, AA

# Standard side-chain heavy atom names; OXT is optional, and modified residues are not guessed.
SIDE={
"ALA":"CB","ARG":"CB CG CD NE CZ NH1 NH2","ASN":"CB CG OD1 ND2","ASP":"CB CG OD1 OD2",
"CYS":"CB SG","GLN":"CB CG CD OE1 NE2","GLU":"CB CG CD OE1 OE2","GLY":"",
"HIS":"CB CG ND1 CD2 CE1 NE2","ILE":"CB CG1 CG2 CD1","LEU":"CB CG CD1 CD2",
"LYS":"CB CG CD CE NZ","MET":"CB CG SD CE","PHE":"CB CG CD1 CD2 CE1 CE2 CZ",
"PRO":"CB CG CD","SER":"CB OG","THR":"CB OG1 CG2","TRP":"CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
"TYR":"CB CG CD1 CD2 CE1 CE2 CZ OH","VAL":"CB CG1 CG2"}
ALIASES={"HID":"HIS","HIE":"HIS","HIP":"HIS","ASH":"ASP","GLH":"GLU","CYX":"CYS","LYN":"LYS"}

def inspect_pdb(path):
    path=Path(path); raw=path.read_text(errors="replace").splitlines(); residues=defaultdict(set); chainnums=defaultdict(set)
    alt=0; hetero=set(); metals=set(); protected=set(); duplicates=0; seen=set()
    for l in raw:
        if not l.startswith(("ATOM  ","HETATM")): continue
        c,num,res=l[21:22].strip(),l[22:27].strip(),l[17:20].strip(); name=l[12:16].strip()
        k=(c,num,res); key=(*k,name,l[16:17])
        if key in seen: duplicates+=1
        seen.add(key)
        if l[16:17].strip(): alt+=1
        residues[k].add(name)
        if res in AA and re.fullmatch(r"-?\d+",num): chainnums[c].add(int(num))
        if l.startswith("HETATM") and res not in AA:
            hetero.add(k)
            if res.upper() in METALS: metals.add(k)
            if res.upper() in PROTECTED: protected.add(k)
    missing=[]
    for (chain,num,res),names in sorted(residues.items()):
        base=ALIASES.get(res,res)
        if base not in SIDE: continue
        absent=sorted(set(("N CA C O "+SIDE[base]).split())-names)
        if absent: missing.append({"chain":chain,"number":num,"residue":res,"missing_atoms":absent})
    jumps=[]
    for c,nums in sorted(chainnums.items()):
        ns=sorted(nums)
        for a,b in zip(ns,ns[1:]):
            if b-a>1: jumps.append({"chain":c,"after":a,"before":b})
    return {"file":path.name,"residues":len(residues),"chains":sorted({k[0] for k in residues}),
            "standard_residues_with_missing_heavy_atoms":missing,"numbering_jumps":jumps,
            "alternate_location_records":alt,"duplicate_atom_records":duplicates,
            "remark465_records":sum(l.startswith("REMARK 465") for l in raw),"remark470_records":sum(l.startswith("REMARK 470") for l in raw),
            "hetero_groups":[list(k) for k in sorted(hetero)],"metal_groups":[list(k) for k in sorted(metals)],"protected_cofactors":[list(k) for k in sorted(protected)]}

def inspect_pdbqt(path):
    aa=atoms(path); charge=[]; bad=0
    for l in atom_lines(path):
        try:
            q=float(l.split()[-2])
            if not math.isfinite(q): raise ValueError()
            charge.append(q)
        except (ValueError,IndexError): bad+=1
    return {"file":Path(path).name,"sha256":digest(path),"atom_count":len(aa),"atom_types":dict(sorted(Counter(a["element"] for a in aa).items())),
            "charge_sum_e":round(sum(charge),4) if not bad else None,"unparsed_charges":bad}

def report(root,rec,ligs,prep_report):
    root=Path(root); prepared=root/"prepared"; original=next((root/"inputs").glob("protein.*"),None)
    if original and original.suffix in {".cif",".mmcif"}: original=prepared/"converted.pdb"
    raw=inspect_pdb(original) if original and original.is_file() and original.suffix==".pdb" else None
    clean=prepared/"receptor_cleaned.pdb"; cleaned=inspect_pdb(clean) if clean.is_file() and original and original.suffix==".pdb" else None
    r=inspect_pdbqt(rec); l=[inspect_pdbqt(x) for x in ligs]
    warnings=["Diagnostics are structural heuristics, not force-field or protonation validation. Numbering jumps may be intentional; REMARK counts include header lines."]
    if raw and raw["metal_groups"]: warnings.append("Metal-containing receptor: manually review coordination, atom parameters and charge treatment.")
    if raw and raw["protected_cofactors"]: warnings.append("Protected cofactors present; verify biological role and parameterization.")
    if cleaned and cleaned["standard_residues_with_missing_heavy_atoms"]: warnings.append("Missing standard heavy-atom names remain in cleaned coordinates; inspect before interpreting docking.")
    if raw and raw["standard_residues_with_missing_heavy_atoms"]: warnings.append("Original structure contains incomplete standard residues; compare repair and cleaned reports.")
    if any(x["unparsed_charges"] for x in [r,*l]): warnings.append("Some PDBQT partial charges could not be parsed.")
    return {"input_structure":raw,"cleaned_structure":cleaned,"receptor":r,"ligands":l,"warnings":warnings,"preparation_warnings":prep_report.get("warnings",[])}
