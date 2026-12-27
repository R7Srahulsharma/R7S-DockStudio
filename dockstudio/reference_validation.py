"""Independent known-site redocking control; no fitting of pose on the crystal ligand."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from .science import atoms, center_size, make_box, write_json, write_csv, digest
from .protocol import _pose_distance
from .prepare import prepare_ligand

def rmsd(reference,pose):
    """Heavy-atom fixed-frame RMSD, symmetry-aware only when both graphs are recovered."""
    try:
        from meeko import PDBQTMolecule,RDKitMolCreate
        from rdkit import Chem
        from rdkit.Chem import rdMolAlign
        def read(p):
            mol=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(Path(p).read_text(),skip_typing=True))[0]
            if mol is None: raise ValueError("No recovered molecule")
            return Chem.RemoveHs(mol)
        a,b=read(reference),read(pose)
        if a.GetNumAtoms()!=b.GetNumAtoms() or Chem.MolToSmiles(a,isomericSmiles=True)!=Chem.MolToSmiles(b,isomericSmiles=True):
            return None,"Chemical graph mismatch"
        v=float(rdMolAlign.CalcRMS(b,a,maxMatches=100000))
        if np.isfinite(v): return round(v,3),"Symmetry-aware heavy-atom RMSD, fixed crystal frame (RDKit CalcRMS; match cap 100000)"
    except Exception:
        pass
    v=_pose_distance(reference,pose)
    return v,"Direct heavy-atom ordered RMSD, fixed frame (not symmetry corrected)" if v is not None else "No reliable atom correspondence"

def heavy(path):
    return np.asarray([a["xyz"] for a in atoms(path) if a["element"] not in {"H","HD","HS","D"}])

def validate(root,rec,settings,engines,dock,run):
    """Run separately supplied crystallographic reference or chemically confirmed unique extracted ligand."""
    root=Path(root); dest=root/"validation"; dest.mkdir(exist_ok=True)
    source=next((root/"inputs").glob("reference.*"),None)
    result={"status":"not_requested","criterion_A":2.0,"engines":{},"warnings":["Known-site redocking tests pose recovery only, not affinity, blind-site accuracy or experimental activity. RMSD ≤2 Å is a conventional screening criterion."]}
    if not source and not settings.get("native_smiles"):
        result["reason"]="Provide a chemically authoritative native reference SDF/MOL/PDBQT in the original receptor coordinate frame, or confirm the unique extracted native ligand with its SMILES."
        write_json(dest/"reference_validation.json",result); return result
    try:
        if not settings.get("reference_confirmed"): raise ValueError("The reference chemical identity and original coordinate frame must be confirmed.")
        refsettings=dict(settings,conformers=1,preserve_geometry=True)
        if not source:
            native=sorted((root/"prepared").glob("native_*.pdb"))
            if len(native)!=1: raise ValueError("Exactly one extracted native group required for template-assisted redocking; otherwise upload a reviewed reference structure.")
            source=native[0]
            refsettings.update(bond_smiles=settings["native_smiles"],pdb_confirm=False)
        result["reference_source"]=str(source.relative_to(root));result["reference_sha256"]=digest(source)
        # SDF/MOL must have an existing 3D conformer, never generate a reference crystal pose.
        if source.suffix in (".sdf",".mol"):
            from rdkit import Chem
            ms=[m for m in Chem.SDMolSupplier(str(source),removeHs=False) if m] if source.suffix==".sdf" else [Chem.MolFromMolFile(str(source),removeHs=False)]
            if len(ms)!=1 or ms[0] is None or not ms[0].GetNumConformers() or not ms[0].GetConformer().Is3D(): raise ValueError("Reference needs a reviewed single molecule with original 3D coordinates.")
        prep=dest/"prepared"; prep.mkdir()
        prepared=prepare_ligand(source,prep,refsettings)[0]
        if source.suffix!=".pdbqt":
            import json
            info=json.loads((prep/"ligand_preparation.json").read_text())
            if not info.get("input_geometry_preserved"): raise ValueError("Reference geometry not preserved; no redocking metric calculated.")
        xyz=heavy(prepared); receptor=heavy(rec)
        if not len(xyz) or not len(receptor): raise ValueError("Reference or receptor has no heavy atoms.")
        d=cKDTree(receptor).query(xyz)[0]
        if float(min(d))<1.2: raise ValueError("Reference overlaps the prepared receptor; check native ligand removal or reference coordinate frame.")
        if float(min(d))>5: raise ValueError("Reference does not contact the prepared receptor; check original coordinate frame.")
        center,size=center_size(xyz,padding=6,minimum=18)
        if max(size)>44: raise ValueError("Reference ligand exceeds supported redocking grid dimensions.")
        box=make_box(center,size,"reference known site","REF")
        result.update(status="attempted",grid=box,reference_min_receptor_distance_A=round(float(min(d)),3))
        for engine in engines:
            attempt=dest/engine
            try:
                actual,poses=dock(engine,attempt,rec,prepared,box,refsettings,run)
                rows=[]
                for i,p in enumerate(sorted(poses,key=lambda x:x["score"]),1):
                    file=attempt/f"pose_{i:03d}.pdbqt"; file.write_text(p["text"])
                    value,method=rmsd(prepared,file)
                    rows.append({"rank":i,"score":p["score"],"reference_rmsd_A":value,"method":method,"file":str(file.relative_to(root))})
                comparable=[r for r in rows if r["reference_rmsd_A"] is not None]
                top=rows[0] if rows else None
                result["engines"][engine]={"status":"evaluated" if comparable else "no_atom_mapping","grid":actual,"rank1":top,
                    "closest_sampled":min(comparable,key=lambda r:r["reference_rmsd_A"]) if comparable else None,
                    "rank1_within_2A":top["reference_rmsd_A"]<=2 if top and top["reference_rmsd_A"] is not None else None,
                    "poses":len(rows)}
                write_csv(attempt/"reference_pose_rmsd.csv",rows)
            except Exception as exc:
                result["engines"][engine]={"status":"failed","error":str(exc)[:2000]}
        result["status"]="evaluated" if any(x["status"]=="evaluated" for x in result["engines"].values()) else "review_required"
    except Exception as exc:
        result.update(status="review_required",reason=str(exc)[:2000])
    write_json(dest/"reference_validation.json",result)
    return result
