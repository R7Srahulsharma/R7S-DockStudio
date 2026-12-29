"""Conservative structure preparation; ambiguity is an error, not a hidden edit."""
from pathlib import Path
import shutil, json, re, sys
import numpy as np
from .science import atoms, coords, write_json, pdb_lines

WATER={"HOH","WAT","DOD"}
METALS={"ZN","MG","MN","CA","FE","CU","CO","NI","NA","K","CD","HG"}

def prepare_receptor(src,dest,settings,run):
    dest.mkdir(exist_ok=True)
    rec=dest/"receptor.pdbqt"
    report={"source":src.name,"warnings":[],"retained_chains":[],"removed_hetero":[],"retained_hetero":[]}
    if src.suffix==".pdbqt":
        aa=atoms(src)
        if any(l.startswith(("ROOT","BRANCH","BEGIN_RES","MODEL")) for l in src.read_text().splitlines()):
            raise ValueError("Supply a single rigid receptor PDBQT, not a ligand or ensemble.")
        shutil.copyfile(src,rec)
        (dest/"receptor_cleaned.pdb").write_text("\n".join(pdb_lines(rec))+"\nEND\n")
        report["warnings"].append("Prepared PDBQT accepted as supplied; automatic chain/hetero removal, repair, protonation and charges bypassed.")
        report["retained_chains"]=sorted(set(a["chain"] for a in aa))
    else:
        if src.suffix in (".cif",".mmcif"):
            import gemmi
            st=gemmi.read_structure(str(src))
            if len(st)!=1: raise ValueError("Please select a single model before docking.")
            st.write_pdb(str(dest/"converted.pdb"))
            src=dest/"converted.pdb"
        from .quality import inspect_pdb
        write_json(dest/"input_structure_quality.json",inspect_pdb(src))
        raw=src.read_text().splitlines()
        if sum(l.startswith("MODEL") for l in raw)>1: raise ValueError("Select a single structural model first.")
        from .chemistry import classify
        clean,native,classification=classify(raw,settings)
        report.update(classification)
        for i,(key,ls) in enumerate(native,1):
            (dest/f"native_{i:02d}.pdb").write_text("\n".join(ls)+"\nEND\n")
        # Keep chain boundaries explicit for OpenMM; preserve numbering and coordinates.
        lines=[]; previous=None
        for l in clean:
            chain=l[21:22]
            if previous is not None and chain!=previous: lines.append("TER")
            lines.append(l); previous=chain
        (dest/"receptor_cleaned.pdb").write_text("\n".join(lines)+"\nEND\n")
        report["warnings"].append("No whole missing-loop reconstruction or pH-specific protonation; Meeko template chemistry must be reviewed.")
        write_json(dest/"protein_preparation.json",report)
        exe=shutil.which("mk_prepare_receptor.py")
        if not exe: raise ValueError("Meeko receptor preparation unavailable; install dependencies or supply PDBQT.")
        def meeko(name):
            run([exe,"--read_pdb",name,"-o","receptor","-p","-j","--write_pdb","receptor_hydrogenated.pdb"],dest,"receptor_preparation.log")
        try:
            meeko("receptor_cleaned.pdb")
        except RuntimeError:
            log=dest/"receptor_preparation.log"
            msg=log.read_text(errors="replace") if log.exists() else ""
            def missing_heavy(message):
                return "Template matching failed" in message and bool(re.search(r"heavy_miss=[1-9][0-9]*",message))
            if not missing_heavy(msg): raise
            shutil.copyfile(log,dest/"receptor_preparation_initial.log")
            shutil.copyfile(dest/"receptor_cleaned.pdb",dest/"receptor_before_repair.pdb")
            def repair_sidechains(input_name, parameterize=True):
                report["warnings"].append("Missing heavy atoms detected; attempting side-chain repair. Review modeled positions.")
                report["repair_report"]="receptor_repair.json"
                write_json(dest/"protein_preparation.json",report)
                run([sys.executable,Path(__file__).with_name("receptor_repair.py").resolve(),input_name,"receptor_repaired.pdb","receptor_repair.json",str(settings.get("seed",42)),str(settings.get("cpu",2))],dest,"receptor_repair.log")
                report["structural_repair"]=json.loads((dest/"receptor_repair.json").read_text())
                write_json(dest/"protein_preparation.json",report)
                if parameterize: meeko("receptor_repaired.pdb")
                return "receptor_repaired.pdb"
            from .terminal_repair import select_candidate, validate, digest
            candidate=select_candidate(raw,clean,msg)
            if candidate is None:
                chosen=repair_sidechains("receptor_before_repair.pdb")
            else:
                retained, terminal_report=candidate
                terminal_path=dest/"terminal_repair_report.json"
                trimmed=dest/"receptor_terminal_trimmed.pdb"
                trimmed.write_text("\n".join(retained)+"\nTER\nEND\n")
                terminal_report["before_sha256"]=digest(dest/"receptor_before_repair.pdb")
                terminal_report["trimmed_sha256"]=digest(trimmed)
                report["terminal_repair_report"]=terminal_path.name
                report["warnings"].extend(terminal_report["warnings"])
                def save_terminal():
                    write_json(terminal_path,terminal_report)
                    report["terminal_repair"]=terminal_report
                    write_json(dest/"protein_preparation.json",report)
                save_terminal()
                try:
                    try:
                        meeko(trimmed.name)
                        chosen=trimmed.name
                        shutil.copyfile(log,dest/"receptor_preparation_after_terminal_trim.log")
                    except RuntimeError:
                        trimmed_msg=log.read_text(errors="replace") if log.exists() else ""
                        shutil.copyfile(log,dest/"receptor_preparation_after_terminal_trim.log")
                        if not missing_heavy(trimmed_msg): raise
                        chosen=repair_sidechains(trimmed.name,parameterize=False)
                    # The initial Meeko pass is only a missing-side-chain diagnostic.
                    # Explicitly construct OXT before final receptor parameterization.
                    completed="receptor_terminal_completed.pdb"
                    oxygen_report="terminal_oxygen_report.json"
                    run([sys.executable,Path(__file__).with_name("terminal_repair.py").resolve(),"--complete-oxygen",chosen,completed,oxygen_report,json.dumps(terminal_report["new_terminal_residue"]),str(settings.get("seed",42)),str(settings.get("cpu",2))],dest,"terminal_oxygen.log")
                    terminal_report["terminal_oxygen"]=json.loads((dest/oxygen_report).read_text())
                    report["warnings"].append("New terminal OXT modeled explicitly before Meeko; not an experimentally observed atom.")
                    save_terminal()
                    chosen=completed
                    meeko(chosen)
                    terminal_report["quality_control"]=validate(trimmed,dest/chosen,dest/"receptor_hydrogenated.pdb",rec,terminal_report["new_terminal_residue"])
                    terminal_report["status"]="passed_coordinate_and_terminal_checks"
                    save_terminal()
                except Exception as exc:
                    terminal_report["status"]="failed"
                    terminal_report["error"]=str(exc)
                    save_terminal()
                    raise
            shutil.copyfile(dest/chosen,dest/"receptor_cleaned.pdb")
    atoms(rec)
    write_json(dest/"protein_preparation.json",report)
    return rec

def prepare_ligand(src,dest,settings):
    if src.suffix==".pdbqt":
        rec=dest/"ligand_01.pdbqt"
        text=src.read_text()
        if "ROOT" not in text or "TORSDOF" not in text or text.count("MODEL")>1:
            raise ValueError("Supply a single flexible ligand PDBQT with ROOT and TORSDOF.")
        shutil.copyfile(src,rec); atoms(rec)
        write_json(dest/"ligand_preparation.json",{"source":src.name,"warnings":["Prepared ligand accepted unchanged; bond connectivity exports require embedded Meeko SMILES mapping."],"conformers":1})
        return [rec]
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    fmt=src.suffix
    if fmt==".sdf":
        ms=[m for m in Chem.SDMolSupplier(str(src),removeHs=False) if m]
        if len(ms)!=1: raise ValueError("Exactly one valid SDF molecule required.")
        mol=ms[0]
    elif fmt==".mol": mol=Chem.MolFromMolFile(str(src),removeHs=False)
    elif fmt==".mol2": mol=Chem.MolFromMol2File(str(src),removeHs=False)
    elif fmt==".pdb":
        from .pdb_ligand import load
        mol,pdb_report=load(src,settings.get("bond_smiles",""),settings.get("pdb_charge",0),settings.get("pdb_confirm",False))
        write_json(dest/"pdb_ligand_chemistry.json",pdb_report)
    elif fmt==".inchi": mol=Chem.MolFromInchi(src.read_text().strip())
    elif fmt in (".smi",".smiles"): mol=Chem.MolFromSmiles(src.read_text().strip())
    else: raise ValueError("Unsupported ligand format.")
    if mol is None: raise ValueError("Ligand could not be parsed; check bond orders and stereochemistry.")
    if len(Chem.GetMolFrags(mol))!=1: raise ValueError("Ligand contains multiple fragments/salts; supply one intended chemical species.")
    # Preserve a supplied 3D conformer as a separate input candidate.
    preserve=bool(settings.get("preserve_geometry",True) and mol.GetNumConformers() and mol.GetConformer().Is3D())
    original=Chem.AddHs(Chem.Mol(mol),addCoords=True) if preserve else None
    mol=Chem.AddHs(mol)
    params=AllChem.ETKDGv3(); params.randomSeed=settings["seed"]; params.pruneRmsThresh=.35; params.numThreads=settings["cpu"]
    n_generate=max(0,settings["conformers"]-int(preserve))
    ids=list(AllChem.EmbedMultipleConfs(mol,numConfs=n_generate,params=params)) if n_generate else []
    if not ids and not preserve: raise ValueError("No valid 3D conformer generated.")
    method="input 3D geometry" if preserve else "ETKDG"
    candidates=[]
    if preserve: candidates.append((original,None,None,"uploaded geometry"))
    if ids:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            method="MMFF94"; optimization=AllChem.MMFFOptimizeMoleculeConfs(mol,numThreads=settings["cpu"],maxIters=500)
        elif AllChem.UFFHasAllMoleculeParams(mol):
            method="UFF"; optimization=AllChem.UFFOptimizeMoleculeConfs(mol,numThreads=settings["cpu"],maxIters=500)
        else: raise ValueError("No supported MMFF/UFF parameters for generated conformers.")
        for cid,(status,energy) in sorted(zip(ids,optimization),key=lambda x:x[1][1]):
            m=Chem.Mol(mol); conf=Chem.Conformer(m.GetConformer(cid)); m.RemoveAllConformers(); m.AddConformer(conf,assignId=True)
            candidates.append((m,status,float(energy),"RDKit "+method))
    paths=[]; energies=[]
    for i,(m,status,energy,source) in enumerate(candidates,1):
        sd=dest/f"ligand_{i:02d}.sdf"
        writer=Chem.SDWriter(str(sd)); writer.write(m); writer.close()
        setups=MoleculePreparation().prepare(m)
        pdbqt,ok,error=PDBQTWriterLegacy.write_string(setups[0])
        if not ok: raise ValueError("Meeko ligand preparation: "+error)
        p=dest/f"ligand_{i:02d}.pdbqt"; p.write_text(pdbqt); paths.append(p)
        energies.append({"file":p.name,"force_field_energy":energy,"converged":None if status is None else status==0,"source":source})
    write_json(dest/"ligand_preparation.json",{"method":method,"input_geometry_preserved":preserve,"requested_conformers":settings["conformers"],"conformers":energies,"smiles":Chem.MolToSmiles(Chem.RemoveHs(mol)),"warnings":["Input chemical state preserved; no pH or tautomer enumeration.",("PDB chemistry: "+pdb_report["method"]+". Review pdb_ligand_chemistry.json.") if fmt==".pdb" else "Verify formal charges and stereochemistry."]})
    return paths
