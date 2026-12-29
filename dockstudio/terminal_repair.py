"""Narrow recovery policy for an N-only final standard residue.

Only a protein-only, single-chain candidate is eligible. All original retained
coordinate records are preserved; the new terminal chemistry is model-dependent.
No ligand/reference coordinates are used to decide eligibility.
"""
import hashlib
import math
import re
from collections import OrderedDict

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
BACKBONE = {"N", "CA", "C", "O"}
ATOM_RECORDS = ("ATOM  ", "HETATM")


def residue(line):
    return (line[21].strip(), line[22:26].strip(),
            line[26].strip(), line[17:20].strip())


def identity(line):
    return residue(line)[:3] + (line[12:16].strip(),)


def xyz(line):
    p = tuple(float(line[i:i+8]) for i in (30,38,46))
    if not all(math.isfinite(v) for v in p):
        raise ValueError("Nonfinite coordinate")
    return p


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select_candidate(raw, cleaned, message):
    """Return (retained lines, provenance) or None; never guess internal repairs."""
    try:
        records = [l for l in cleaned if l.startswith(ATOM_RECORDS)]
        if not records or any(not l.startswith("ATOM  ") or residue(l)[3] not in AA
                              or l[16].strip() for l in records):
            return None
        groups = OrderedDict()
        last = None
        for l in records:
            k = residue(l)
            if k != last and k in groups:
                return None
            last = k
            name = l[12:16].strip()
            names = groups.setdefault(k, {})
            if name in names:
                return None
            xyz(l)
            names[name] = l
        if len(groups) < 2 or len({k[0] for k in groups}) != 1:
            return None
        prev, final = list(groups)[-2:]
        if set(groups[final]) != {"N"} or any(
                not BACKBONE <= set(names) for k, names in groups.items() if k != final):
            return None
        if prev[2] or final[2] or int(final[1]) != int(prev[1]) + 1:
            return None
        if "OXT" in groups[prev]:
            return None
        # Require actual Meeko failure of this specific terminal residue.
        label = final[0] + ":" + final[1]
        if not re.search(r"(?<![\w:])" + re.escape(label) + r"(?![\w])", message):
            return None
        # No correction across an unresolved chain break, hidden alternate,
        # or an explicit connection involving the affected end.
        raw_chain_atoms = [(i,l) for i,l in enumerate(raw)
                           if l.startswith("ATOM  ") and l[21].strip() == final[0]]
        if not raw_chain_atoms or residue(raw_chain_atoms[-1][1]) != final:
            return None
        terminal_raw = [(i,l) for i,l in raw_chain_atoms if residue(l) == final]
        if len(terminal_raw) != 1 or terminal_raw[0][1][16].strip():
            return None
        if terminal_raw[0][1][12:16].strip() != "N":
            return None
        prior_c = [(i,l) for i,l in raw_chain_atoms
                   if residue(l) == prev and l[12:16].strip() == "C"]
        if len(prior_c) != 1 or prior_c[0][0] >= terminal_raw[0][0]:
            return None
        if any(l.startswith("TER") for l in raw[prior_c[0][0]+1:terminal_raw[0][0]]):
            return None
        # A nonstandard residue assigned the same residue ID is ambiguous.
        if any(l.startswith("HETATM") and residue(l)[:3] in {prev[:3],final[:3]}
               for l in raw):
            return None
        affected = {prev[:3], final[:3]}
        serial = int(terminal_raw[0][1][6:11])
        for l in raw:
            if l.startswith("LINK"):
                if ((l[21:22].strip(), l[22:26].strip(), l[26:27].strip()) in affected
                    or (l[51:52].strip(), l[52:56].strip(), l[56:57].strip()) in affected):
                    return None
            if l.startswith("CONECT"):
                fields = [l[i:i+5].strip() for i in range(6,len(l),5)]
                if any(s and s.isdigit() and int(s) == serial for s in fields):
                    return None
        n = groups[final]["N"]
        if n[76:78].strip().upper() not in {"", "N"}:
            return None
        d = math.dist(xyz(groups[prev]["C"]),xyz(n))
        if not 1.0 <= d <= 1.8:
            return None
        retained = [l for l in records if residue(l) != final]
        if len(records) - len(retained) != 1:
            return None
        return retained, {
            "policy":"N-only C-terminal fragment removal (single-chain standard protein)",
            "status":"candidate",
            "removed_residue":list(final),
            "removed_atoms":["N"],
            "removed_atom_record":n,
            "new_terminal_residue":list(prev),
            "original_peptide_CN_distance_A":d,
            "original_atom_count":len(records),
            "retained_atom_count":len(retained),
            "reference_ligand_used_for_decision":False,
            "warnings":[
                "An observed incomplete terminal nitrogen was removed; this changes terminal chemistry.",
                "No missing backbone or whole-residue reconstruction is attempted.",
                "Review terminal chemistry, modeled atoms, and biological relevance before interpreting docking."
            ]
        }
    except (ValueError, IndexError, KeyError):
        return None


def _coordinates(path, pdbqt=False):
    result = {}
    for line in path.read_text().splitlines():
        if not line.startswith(ATOM_RECORDS):
            continue
        if pdbqt:
            # PDBQT merges nonpolar hydrogen atoms; validate heavy atoms only.
            if line.split()[-1] in {"H","HD","HS","D"}:
                continue
        elif line[76:78].strip().upper() in {"H","D"} or line[12:16].strip().lstrip("0123456789").startswith(("H","D")):
            continue
        k = identity(line)
        if k in result:
            raise ValueError("Duplicate heavy atom identity: " + str(k))
        result[k] = xyz(line)
    if not result:
        raise ValueError("No heavy atom coordinates in " + path.name)
    return result


def validate(trimmed, repaired, hydrogenated, pdbqt, terminal):
    """Fail closed if original heavy atoms change, or new terminal OXT fails QC."""
    original = _coordinates(trimmed)
    prepared = _coordinates(repaired)
    final = list(terminal[:3])
    quality = {}
    for label,path,tol,qt in [
        ("sidechain_repair",repaired,0.000001,False),
        ("meeko_pdb",hydrogenated,0.02,False),
        ("meeko_pdbqt",pdbqt,0.02,True),
    ]:
        coords = _coordinates(path,pdbqt=qt)
        mapping="identity"
        exchanges=[]
        direct_prepared_delta=None
        if label != "sidechain_repair":
            if set(prepared)!=set(coords):
                raise ValueError(label+" prepared heavy atom identity set mismatch; missing "+
                                 str(sorted(set(prepared)-set(coords))[:8])+"; extra "+
                                 str(sorted(set(coords)-set(prepared))[:8]))
            direct_prepared_delta=max(math.dist(v,coords[k]) for k,v in prepared.items())
            # Permit only explicitly named chemical symmetry pairs and only
            # when both positions match reciprocally. No nearest-atom search.
            input_res={identity(l):residue(l)[3] for l in repaired.read_text().splitlines()
                       if l.startswith(ATOM_RECORDS)}
            output_res={identity(l):residue(l)[3] for l in path.read_text().splitlines()
                        if l.startswith(ATOM_RECORDS)}
            atom_fields={identity(l):l.split() for l in path.read_text().splitlines()
                         if l.startswith(ATOM_RECORDS)}
            pairs=[(tuple(final+["O"]),tuple(final+["OXT"]),"terminal_O_OXT_name_exchange")]
            for k in prepared:
                if k[3]=="CD1" and input_res.get(k)=="LEU":
                    pairs.append((k,k[:3]+("CD2",),"LEU_CD1_CD2_name_exchange"))
            coords=dict(coords)
            for a,b,kind in pairs:
                if not all(k in prepared and k in coords for k in (a,b)):
                    continue
                if kind.startswith("LEU") and any(input_res.get(k)!="LEU" or output_res.get(k)!="LEU" for k in (a,b)):
                    continue
                direct=max(math.dist(prepared[a],coords[a]),math.dist(prepared[b],coords[b]))
                swapped=max(math.dist(prepared[a],coords[b]),math.dist(prepared[b],coords[a]))
                if direct>tol and swapped<=tol:
                    if qt:
                        pa,pb=atom_fields[a],atom_fields[b]
                        wanted="C" if kind.startswith("LEU") else "OA"
                        qa,qb=float(pa[-2]),float(pb[-2])
                        if pa[-1]!=wanted or pb[-1]!=wanted or not all(math.isfinite(q) for q in (qa,qb)) or abs(qa-qb)>0.02:
                            raise ValueError(label+" exchanged symmetry atoms have inconsistent PDBQT parameters: "+str(a))
                    coords[a],coords[b]=coords[b],coords[a]
                    exchanges.append({"residue":list(a[:3]),"residue_name":input_res[a],
                                      "atoms":[a[3],b[3]],"kind":kind,"max_pair_delta_A":swapped})
            if exchanges:
                mapping="+".join(sorted(set(x["kind"] for x in exchanges)))
        missing = set(original) - set(coords)
        if missing:
            raise ValueError(label + " missing retained heavy atoms: " + str(sorted(missing)[:8]))
        delta = max(math.dist(v,coords[k]) for k,v in original.items())
        if delta > tol:
            raise ValueError(label + " retained coordinate change exceeds tolerance: " + str(delta))
        result = {"retained_heavy_atoms":len(original),"max_coordinate_change_A":delta,
                  "tolerance_A":tol,"sha256":digest(path),"coordinate_mapping":mapping}
        if direct_prepared_delta is not None:
            result["direct_name_based_max_prepared_change_A"]=direct_prepared_delta
            result["mapping_scope"]="Only the new terminal O/OXT and chemically equivalent LEU CD1/CD2 pairs may exchange names; no other atom remapping or coordinate alignment."
            result["verified_name_exchanges"]=exchanges
        if label != "sidechain_repair":
            missing_prepared=set(prepared)-set(coords)
            if missing_prepared:
                raise ValueError(label+" missing modeled or original prepared heavy atoms: "+str(sorted(missing_prepared)[:8]))
            prepared_delta=max(math.dist(v,coords[k]) for k,v in prepared.items())
            if prepared_delta>tol:
                raise ValueError(label+" prepared atom coordinate change: "+str(prepared_delta))
            result["max_prepared_coordinate_change_A"]=prepared_delta
            c, oxt = tuple(final+["C"]), tuple(final+["OXT"])
            if c not in coords or oxt not in coords:
                raise ValueError(label + " does not contain identifiable new terminal C and OXT")
            d = math.dist(coords[c],coords[oxt])
            if not 1.1 <= d <= 1.6:
                raise ValueError(label + " unexpected terminal C-OXT distance: " + str(d))
            result["terminal_C_OXT_distance_A"] = d
            result["terminal_C_O_distance_A"]=math.dist(coords[c],coords[tuple(final+["O"])])
            if qt:
                terminals={identity(l):l.split() for l in path.read_text().splitlines()
                           if l.startswith(ATOM_RECORDS) and identity(l)[:3]==tuple(final)}
                oxygen={}
                for name in ("O","OXT"):
                    parts=terminals[tuple(final+[name])]
                    charge=float(parts[-2])
                    if parts[-1]!="OA" or not math.isfinite(charge) or charge>=0:
                        raise ValueError("Unexpected terminal oxygen PDBQT type or charge: "+name)
                    oxygen[name]={"type":parts[-1],"partial_charge_e":charge}
                result["terminal_oxygen_parameters_native_names"]=oxygen
                result["terminal_residue_partial_charge_sum_e"]=sum(float(parts[-2]) for parts in terminals.values())
        quality[label] = result
    return quality


def merge_modeled_oxygen(lines, modeled, terminal):
    """Return source lines plus exactly one modeled OXT, preserving retained records."""
    key=tuple(terminal)
    records=[l for l in lines if l.startswith(ATOM_RECORDS)]
    if not records or residue(records[-1])!=key or any(not l.startswith("ATOM  ") for l in records):
        raise ValueError("OXT target is not the last standard protein residue")
    existing={identity(l):l for l in records}
    if len(existing)!=len(records):
        raise ValueError("Duplicate original atom identifiers")
    ckey=key[:3]+("C",)
    okey=key[:3]+("O",)
    xtkey=key[:3]+("OXT",)
    if ckey not in existing or okey not in existing or xtkey in existing:
        raise ValueError("OXT completion requires original C and O, with no existing OXT")
    generated={identity(l):l for l in modeled if l.startswith(ATOM_RECORDS)}
    if xtkey not in generated or residue(generated[xtkey])!=key:
        raise ValueError("OXT model did not contain the intended oxygen")
    new=generated[xtkey]
    p=xyz(new)
    for atom in ("C","CA","O"):
        k=key[:3]+(atom,)
        if k not in generated or math.dist(xyz(existing[k]),xyz(generated[k]))>0.02:
            raise ValueError("Modeled terminal anchor moved: "+atom)
    d=math.dist(p,xyz(existing[ckey]))
    if not 1.1<=d<=1.6:
        raise ValueError("Unexpected modeled C-OXT distance: "+str(d))
    # An oxygen is bonded to C; other very short contacts require review.
    distances=[(math.dist(p,xyz(l)),k) for k,l in existing.items()
               if k!=ckey and l[76:78].strip().upper() not in {"H","D"}]
    closest,nearest=min(distances)
    if closest<1.6:
        raise ValueError("Modeled OXT has a severe nonbonded heavy-atom contact: "+str(nearest))
    serial=max(int(l[6:11]) for l in records)+1
    if serial>99999:
        raise ValueError("PDB serial limit exceeded")
    new="ATOM  "+f"{serial:5d}"+new[11:]
    # Insert before TER/END, never overwrite an original coordinate.
    last=max(i for i,l in enumerate(lines) if l.startswith(ATOM_RECORDS))
    output=lines[:last+1]+[new]+lines[last+1:]
    return output,{"added_atom":"OXT","residue":list(key),"xyz_A":p,
                   "C_OXT_distance_A":d,"nearest_other_heavy_atom":list(nearest),
                   "nearest_other_heavy_atom_distance_A":closest,"retained_records_modified":False}


def planar_oxygen_model(lines, terminal):
    """Idealized planar terminal carboxylate; all heavy-atom anchors fixed.

    Both observed bonds define the local plane. The new oxygen is placed along
    the external bisector at a 1.25 A C-O target. No ligand positions, global
    optimization, or relaxation of observed coordinates is used.
    """
    key=tuple(terminal)
    records=[line for line in lines if line.startswith(ATOM_RECORDS)]
    names={l[12:16].strip():l for l in records if residue(l)==key}
    if not {"C","CA","O"}<=set(names) or "OXT" in names:
        raise ValueError("Missing or ambiguous terminal anchors for planar OXT")
    c,ca,o=(xyz(names[a]) for a in ("C","CA","O"))
    def norm(v):return math.sqrt(sum(x*x for x in v))
    u=tuple(a-b for a,b in zip(ca,c))
    v=tuple(a-b for a,b in zip(o,c))
    lu,lv=norm(u),norm(v)
    if not (1.35<=lu<=1.65 and 1.10<=lv<=1.40):
        raise ValueError("Unexpected observed CA-C or C-O bond length")
    u=tuple(a/lu for a in u)
    v=tuple(a/lv for a in v)
    def angle(a,b):
        return math.degrees(math.acos(max(-1.0,min(1.0,sum(x*y for x,y in zip(a,b))))))
    theta=angle(u,v)
    if not 100<=theta<=135:
        raise ValueError("Unexpected observed CA-C-O angle: "+str(theta))
    w=tuple(-a-b for a,b in zip(u,v))
    lw=norm(w)
    if lw<1e-8:
        raise ValueError("Degenerate terminal anchor geometry")
    w=tuple(a/lw for a in w)
    target=1.25
    p=tuple(a+target*b for a,b in zip(c,w))
    # Copy only formatting and residue identity from the observed oxygen.
    # Modeled OXT receives its own atom identity, occupancy and B-factor.
    template=names["O"]
    new=template[:12]+" OXT"+template[16:30]+"".join(f"{x:8.3f}" for x in p)+"  1.00  0.00"+template[66:76]+" O"
    distance=math.dist(c,xyz(new))
    if abs(distance-target)>0.002:
        raise ValueError("Unexpected coordinate rounding of modeled OXT")
    details={"model":"external bisector in fixed CA-C-O plane",
             "target_C_OXT_distance_A":target,
             "observed_CA_C_A":lu,"observed_C_O_A":lv,
             "observed_CA_C_O_degrees":theta,
             "modeled_CA_C_OXT_degrees":angle(u,w),
             "modeled_O_C_OXT_degrees":angle(v,w),
             "reference_ligand_used":False,
             "warning":"Idealized local carboxylate geometry; no refinement or experimental observation of OXT."}
    return records+[new],details


def complete_oxygen(source,destination,report_path,terminal,seed,cpu):
    """Only reconstruct the one explicitly requested missing C-terminal oxygen."""
    import json, os
    from pathlib import Path
    os.environ["OPENMM_CPU_THREADS"]=str(cpu)
    source,destination,report_path=map(Path,(source,destination,report_path))
    report={"status":"checking","source_sha256":digest(source),"seed":seed,"cpu_threads":cpu,
            "method":"PDBFixer missing-terminal detection; idealized fixed-anchor planar OXT"}
    def save():
        report_path.write_text(json.dumps(report,indent=2)+"\n")
    try:
        import openmm
        from pdbfixer import PDBFixer
        lines=source.read_text().splitlines()
        fixer=PDBFixer(filename=str(source),platform=openmm.Platform.getPlatformByName("CPU"))
        fixer.findMissingResidues()
        fixer.missingResidues={}
        fixer.findMissingAtoms()
        if fixer.missingAtoms:
            raise ValueError("Other heavy atoms remain missing; terminal-only modeling refused")
        def key(r):
            return (r.chain.id.strip(),str(r.id).strip(),r.insertionCode.strip(),r.name)
        choices={r:names for r,names in fixer.missingTerminals.items() if key(r)==tuple(terminal)}
        if len(choices)!=1 or set(next(iter(choices.values())))!={"OXT"}:
            raise ValueError("PDBFixer did not identify exactly the requested missing terminal OXT")
        modeled,geometry=planar_oxygen_model(lines,terminal)
        output,details=merge_modeled_oxygen(lines,modeled,terminal)
        report["geometry_model"]=geometry
        destination.write_text("\n".join(output)+"\n")
        report.update(details,status="reconstructed",output_sha256=digest(destination))
        save()
        print("Reconstructed one terminal OXT; all source records retained.")
    except Exception as e:
        report.update(status="failed",error=str(e))
        save()
        raise


if __name__=="__main__":
    import json,sys
    if len(sys.argv)!=8 or sys.argv[1]!="--complete-oxygen":
        raise SystemExit("Usage: terminal_repair.py --complete-oxygen input output report terminal-json seed cpu")
    complete_oxygen(*sys.argv[2:5],json.loads(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]))
