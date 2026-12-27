"""Conservative local structural classification; heuristics explicitly reported."""
from collections import defaultdict
import re
import numpy as np
from scipy.spatial import cKDTree

AA=set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE SEC PYL HIE HID HIP CYX ASH GLH LYN".split())
NA=set("A C G U I T DA DC DG DT DU DI ADE CYT GUA THY URA 5IU 5MC PSU".split())
WATER={"HOH","WAT","DOD"}
METALS=set("ZN MG MN CA FE CU CO NI NA K CD HG SR BA CS LI AL PB CR V MO W Y".split())
PROTECTED=set("HEM HEC HEA FAD FMN NAD NAP NAI NDP ATP ADP AMP GTP GDP GMP SAM SAH PLP PMP COA NCO B12 CBL TPP THF NAG MAN BMA FUC GAL GLC BGC".split())
ADDITIVES=set("GOL EDO PEG PG4 PGE P6G MPD DMS DTT SO4 PO4 ACT ACE ACY FMT CL BR NO3".split())

def residue(l): return (l[21:22].strip(), l[22:27].strip(), l[17:20].strip().upper())
def element(l):
    e=l[76:78].strip().upper()
    if e: return e
    return re.sub(r"[^A-Za-z]","",l[12:16])[:1].upper()
def xyz(l): return [float(l[i:i+8]) for i in (30,38,46)]

def classify(raw, settings):
    records=[l for l in raw if l.startswith(("ATOM  ","HETATM"))]
    if not records: raise ValueError("No coordinate records")
    group=defaultdict(list)
    for l in records: group[residue(l)].append(l)
    polymer=defaultdict(lambda: {"protein":0,"nucleic_acid":0})
    for (chain,num,name),ls in group.items():
        if name in AA: polymer[chain]["protein"]+=1
        if name in NA: polymer[chain]["nucleic_acid"]+=1
    protein_chains={c for c,p in polymer.items() if p["protein"]>0}
    na_chains={c for c,p in polymer.items() if p["nucleic_acid"]>0 and not p["protein"]}
    if not protein_chains: raise ValueError("No recognizable protein chains; supply a reviewed receptor PDBQT.")
    requested=settings.get("chain","").strip()
    if requested and requested not in protein_chains: raise ValueError("Selected chain is not a recognized protein chain.")
    selected={requested} if requested else protein_chains
    protein_only=settings.get("protein_only",True)
    removed_polymers=[]; kept=[]
    for l in records:
        c,n,r=residue(l)
        if (protein_only and (c in na_chains or r in NA)) or (requested and c!=requested):
            removed_polymers.append((c,n,r)); continue
        kept.append(l)
    # Resolve alternate locations as a single occupancy-ranked residue conformer.
    byres=defaultdict(list)
    for l in kept: byres[residue(l)].append(l)
    resolved=[]; altcount=0
    for rk,ls in byres.items():
        alts=defaultdict(list)
        for l in ls:
            if l[16:17].strip():
                try: occ=float(l[54:60])
                except ValueError: occ=0
                alts[l[16]].append(occ)
        pick=max(alts,key=lambda a:(sum(alts[a])/len(alts[a]),a=="A")) if alts else ""
        unique={}
        for l in ls:
            a=l[16:17].strip()
            if a and a!=pick: continue
            k=l[12:16]
            if k not in unique or not a: unique[k]=l[:16]+" "+l[17:]
        altcount+=len(ls)-len(unique)
        resolved.extend(unique.values())
    groups=defaultdict(list)
    for l in resolved: groups[residue(l)].append(l)
    prot=[l for l in resolved if residue(l)[0] in selected and residue(l)[2] in AA and element(l) not in {"H","D"}]
    if not prot: raise ValueError("No protein atoms after chain selection")
    tree=cKDTree([xyz(l) for l in prot])
    remove={s.strip().upper() for s in settings.get("remove_het","").split(",") if s.strip()}
    if remove & (METALS|PROTECTED): raise ValueError("Automatic removal of protected metals/cofactors is blocked; use an expert-prepared PDBQT.")
    links=set()
    for l in raw:
        if l.startswith("LINK"):
            links.add((l[21:22].strip(),l[22:27].strip(),l[17:20].strip().upper()))
            links.add((l[51:52].strip(),l[52:57].strip(),l[47:50].strip().upper()))
    flags=[]; candidates=[]; groups_info=[]
    for rk,ls in groups.items():
        c,n,name=rk
        if name in AA or name in NA or not all(l.startswith("HETATM") for l in ls):
            continue
        heavy=[l for l in ls if element(l) not in {"H","D"}]
        els=[element(l) for l in heavy]
        distance=float(min(tree.query([xyz(l) for l in heavy])[0])) if heavy else 1e6
        protected=name in METALS|PROTECTED or bool(set(els)&METALS) or rk in links or distance<1.8
        if name in WATER: action="water"
        elif name in remove and protected: raise ValueError("Requested removal is linked, metal-containing or otherwise protected: "+" ".join(rk))
        elif name in remove: action="explicit_ligand"
        elif protected: action="retain_protected"
        elif name in ADDITIVES: action="additive" if settings.get("auto_hetero",True) else "retain"
        elif len(heavy)>=8 and els.count("C")>=6 and 1.8<=distance<=5.0:
            action="candidate"; candidates.append(rk)
        else: action="retain"
        groups_info.append({"key":list(rk),"residue":name,"heavy_atoms":len(heavy),"min_protein_distance_A":round(distance,3),"action":action})
    # A unique organic residue type can represent equivalent ligands on multiple chains.
    # It is still a heuristic, never a verified ligand/cofactor assignment.
    unique_types={rk[2] for rk in candidates}
    for g in groups_info:
        if g["action"]=="candidate":
            if settings.get("auto_hetero",True) and len(unique_types)==1:
                g["action"]="putative_native_ligand"
                flags.append("Putative native ligand removed by heuristic; verify biological role: "+str(g["key"]))
            else:
                g["action"]="retain_ambiguous"
                flags.append("Ambiguous organic group retained; binding site may be occupied: "+str(g["key"]))
    native=[]; drop=set()
    for g in groups_info:
        k=tuple(g["key"])
        if g["action"] in {"water","additive","explicit_ligand","putative_native_ligand"}:
            drop.add(k)
        if g["action"] in {"explicit_ligand","putative_native_ligand"}: native.append((k,groups[k]))
    cleaned=[l for l in resolved if residue(l) not in drop]
    if removed_polymers: flags.append("Nonselected chains or nucleic acid residues removed; apo/interface biology requires review.")
    if altcount: flags.append("Alternate conformations resolved consistently per residue by average occupancy.")
    if any(g["action"].startswith("retain") and (g["residue"] in METALS or g["action"]=="retain_protected") for g in groups_info):
        flags.append("Protected cofactors, ions or linked groups retained. General docking scores may not describe their chemistry; expert validation required.")
    flags.append("Biological assembly and protonation states are not inferred. All selected protein chains in the supplied model retained.")
    report={"retained_chains":sorted({residue(l)[0] for l in cleaned if residue(l)[2] in AA}),
            "detected_protein_chains":sorted(protein_chains),"detected_nucleic_acid_chains":sorted(na_chains),
            "excluded_polymer_residues":[list(k) for k in sorted(set(removed_polymers))],
            "hetero_groups":groups_info,"removed_hetero":[g["key"] for g in groups_info if tuple(g["key"]) in drop],
            "retained_hetero":[g["key"] for g in groups_info if tuple(g["key"]) not in drop],
            "alternate_atom_records_removed":altcount,"warnings":list(dict.fromkeys(flags))}
    return cleaned,native,report
