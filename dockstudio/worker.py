import sys, subprocess, shutil, time, traceback, os
from pathlib import Path
from .science import *
from .engines import capabilities, dock
from .prepare import prepare_receptor, prepare_ligand
from .pockets import discover
from .protocol import resolve as resolve_protocol, seed_for, convergence

def main(root):
    root=Path(root).resolve()
    config=resolve_protocol(json.loads((root/"settings.json").read_text())); state={"status":"running","stage":"Preparing","progress":2,"messages":[]}
    start=time.time()
    def update(stage,progress,message=None,**kw):
        state.update(stage=stage,progress=progress,elapsed_seconds=round(time.time()-start),**kw)
        if message:
            state["messages"].append(message)
            with (root/"execution.log").open("a") as f: f.write(message+"\n")
        write_json(root/"status.json",state)
    def run(command,cwd,log):
        command=list(map(str,command))
        with (root/"commands.jsonl").open("a") as f: f.write(json.dumps({"cwd":str(cwd.relative_to(root)),"argv":command})+"\n")
        with (cwd/log).open("w") as out:
            p=subprocess.run(command,cwd=cwd,stdout=out,stderr=subprocess.STDOUT,timeout=3600)
        if p.returncode:
            tail=(cwd/log).read_text(errors="replace").splitlines()[-12:]
            error=" | ".join(x.strip() for x in tail if x.strip())[-1200:]
            raise RuntimeError(f"{Path(command[0]).name} exited with code {p.returncode}; see {cwd.relative_to(root)}/{log}. {error}")
    update("Checking dependencies",3,"Checking native engine availability")
    try:
        caps=capabilities(); requested=["vina","ad4"] if config["engine"]=="both" else [config["engine"]]
        for eng in requested:
            if eng=="vina" and not caps["vina"]: raise ValueError("Vina engine is not installed.")
            if eng=="ad4" and not(caps["autodock4"] and caps["autogrid4"]): raise ValueError("AutoDock4 and AutoGrid4 are missing from PATH. Install both or choose Vina.")
        inputs=root/"inputs"; prepared=root/"prepared"
        versions={}
        for binary in ("vina","autodock4","autogrid4"):
            exe=shutil.which(binary)
            if exe:
                try:
                    v=subprocess.run([exe,"--version"],capture_output=True,text=True,timeout=10)
                    versions[binary]=(v.stdout+v.stderr).strip()[:1500]
                except Exception as e: versions[binary]=str(e)
        write_json(root/"provenance.json",{"engine_versions":versions,"engines":caps,"settings":config,"inputs":{p.name:digest(p) for p in inputs.iterdir()}})
        update("Preparing protein",8,"Preparing receptor; retained chains and hetero groups logged.")
        rec=prepare_receptor(next(inputs.glob("protein.*")),prepared,config,run)
        update("Preparing ligand",16,"Generating or validating ligand conformers.")
        ligs=prepare_ligand(next(inputs.glob("ligand.*")),prepared,config)
        # Record actual preparation choices before any docking attempts.
        prep_report=json.loads((prepared/"protein_preparation.json").read_text())
        ligand_report=json.loads((prepared/"ligand_preparation.json").read_text())
        from .quality import report as quality_report
        quality=quality_report(root,rec,ligs,prep_report)
        write_json(prepared/"structure_quality.json",quality)
        update("Discovering binding regions",25,"Generating candidate search boxes.")
        boxes=discover(rec,ligs,root/"pockets",config,run)
        write_json(root/"pockets"/"candidate_grids.json",boxes)
        allrows=[]; failed=[]; results=root/"results"; results.mkdir()
        attempts=[]
        write_json(root/"sampling_plan.json",{"mode":config["mode"],"actual_pockets":len(boxes),"actual_conformers":len(ligs),"screen_seeds_per_pair":config["seed_count"],"screen_seeds":[seed_for(config["seed"],i) for i in range(config["seed_count"])],"engines":requested,"refine":config["refine"]})
        # Fail early on engine-wide parse errors rather than retrying five identical failures.
        if "vina" in requested:
            preflight=root/"vina_preflight"; preflight.mkdir()
            try:
                for lig in ligs:
                    run([sys.executable,str(Path(__file__).with_name("vina_preflight.py").resolve()),str(rec),str(lig),str(config["cpu"])],preflight,lig.stem+".log")
            except Exception as exc:
                if requested==["vina"]: raise
                failed.append({"engine":"vina","pocket":"preflight","stage":"validation","conformer":lig.stem,"error":str(exc)})
                requested.remove("vina")
                update("Input validation",25,"Vina preflight failed; continuing independent AutoDock4 workflow: "+str(exc))
        def attempt(eng,box,lig,stage,step,total,seed_index=0,refinement=False):
            directory=root/eng/f'{box["id"]}_{lig.stem}_{stage}_s{seed_index+1:02d}'
            update("Docking "+eng,28+int(58*step/max(total,1)),f"{eng} · {box['id']} · {lig.stem} · {stage}")
            s=config.copy(); s["seed"]=seed_for(config["seed"],seed_index,refinement)
            if refinement: s.update(exhaustiveness=min(128,config["exhaustiveness"]*2),ad4_runs=min(100,config["ad4_runs"]*2))
            try:
                actual,poses=dock(eng,directory,rec,lig,box,s,run)
                for j,p in enumerate(sorted(poses,key=lambda p:p["score"]),1):
                    posefile=directory/f"pose_{j:03d}.pdbqt"; posefile.write_text(p.pop("text"))
                    xyz=coords(posefile)
                    centroid=xyz.mean(0).round(3).tolist()
                    row={**p,"engine":eng,"pocket":box["id"],"source":box["source"],"stage":stage,"conformer":lig.stem,"pose":j,"center":actual["center"],"size":actual["size"],"centroid":centroid,"file":str(posefile.relative_to(root)),"seed":s["seed"]}
                    if "npts" in actual: row.update(npts=actual["npts"],spacing=actual["spacing"])
                    allrows.append(row)
                attempts.append({"engine":eng,"pocket":box["id"],"conformer":lig.stem,"stage":stage,"seed":s["seed"],"status":"success","poses":len(poses)})
                return min((r for r in allrows if r["engine"]==eng and r["pocket"]==box["id"] and r["stage"]==stage and r["conformer"]==lig.stem and r["seed"]==s["seed"]),key=lambda r:r["score"])
            except Exception as exc:
                failed.append({"engine":eng,"pocket":box["id"],"stage":stage,"conformer":lig.stem,"seed":s["seed"],"error":str(exc)})
                attempts.append({**failed[-1],"status":"failed"})
                update("Docking "+eng,state["progress"],"Failed attempt: "+str(exc))
                return None
        total=len(requested)*(len(ligs)*len(boxes)*config["seed_count"]+(2 if config["refine"] and config["strategy"]!="manual" else 0)); step=0
        for eng in requested:
            starts=[]
            for box in boxes:
                for lig in ligs:
                    for si in range(config["seed_count"]):
                        a=attempt(eng,box,lig,"screen",step,total,si); step+=1
                        if a: starts.append(a)
                        write_json(root/"sampling_attempts.json",attempts)
            if config["refine"] and config["strategy"]!="manual":
                used=set()
                for candidate in sorted(starts,key=lambda r:r["score"]):
                    if candidate["pocket"] in used: continue
                    used.add(candidate["pocket"])
                    new=next(b for b in boxes if b["id"]==candidate["pocket"])
                    attempt(eng,new,prepared/(candidate["conformer"]+".pdbqt"),"refine",step,total,0,True); step+=1
                    write_json(root/"sampling_attempts.json",attempts)
                    if len(used)>=2: break
        from .reference_validation import validate
        if config.get("native_smiles") or any(inputs.glob("reference.*")):
            update("Reference ligand redocking",88,"Running separate known-site redocking control; not included in screening ranks.")
        validation=validate(root,rec,config,requested,dock,run)
        update("Analysing results",90,"Extracting actual pose coordinates and distance-based contacts.")
        summary={}; review_flags=[]
        for eng in requested:
            subset=sorted((r for r in allrows if r["engine"]==eng),key=lambda r:r["score"])
            if not subset: continue
            for i,r in enumerate(subset,1): r["rank"]=i
            best=subset[0]; pose=root/best["file"]
            ligand_heavy=[a["xyz"] for a in atoms(pose) if a["element"].upper() not in {"H","HD","HS"}]
            contacts=nearby_residues(rec,ligand_heavy or coords(pose))
            from scipy.spatial import cKDTree
            receptor_heavy=[a["xyz"] for a in atoms(rec) if a["element"].upper() not in {"H","HD","HS"}]
            min_dist=float(min(cKDTree(receptor_heavy).query(ligand_heavy)[0])) if receptor_heavy and ligand_heavy else None
            pose_check={"minimum_heavy_atom_distance_A":round(min_dist,3) if min_dist is not None else None,"close_overlap_warning":min_dist is not None and min_dist<1.2,"contact_count":len(contacts),"scope":"Simple distance checks only; not validated interaction chemistry."}


            dest=results/eng; dest.mkdir()
            shutil.copyfile(pose,dest/"best_pose.pdbqt")
            # Receptor and ligand PDBQT records converted to PDB for viewing, no topology claim.
            receptor_lines=pdb_lines(rec); ligand_lines=pdb_lines(pose)
            receptor_atoms=atoms(rec)
            used_chains={a["chain"] for a in receptor_atoms}
            existing_resnums={(a["chain"],a["resnum"]) for a in receptor_atoms}
            ligand_chain=next((x for x in "ZYXWVUTSRQPONMLKJIHGFEDCBAabcdefghijklmnopqrstuvwxyz0123456789" if x not in used_chains),None)
            ligand_chain=ligand_chain or "Z"
            ligand_number=next((i for i in range(1,10000) if (ligand_chain,str(i)) not in existing_resnums),None) if ligand_chain in used_chains else 1
            def reserial(ls,start,ligand=False):
                out=[]
                for i,l in enumerate(ls,start):
                    if ligand: l="HETATM"+l[6:17]+f"LIG {ligand_chain}{ligand_number:4d}"+l[26:]
                    out.append(l[:6]+f"{i:5d}"+l[11:])
                return out
            if ligand_number is not None and len(receptor_lines)+len(ligand_lines)<100000:
                (dest/"best_complex.pdb").write_text("\n".join(reserial(receptor_lines,1)+["TER"]+reserial(ligand_lines,len(receptor_lines)+2,True)+["END"])+"\n")
            plip={"status":"not_requested"}
            if config.get("plip_analysis"):
                from .plip_analysis import run_plip
                if (dest/"best_complex.pdb").is_file(): plip=run_plip(dest/"best_complex.pdb",dest/"plip",run,ligand_chain,str(ligand_number))
                else: plip={"status":"review_required","reason":"Complex PDB unavailable."}
            if plip["status"] in {"review_required","unavailable"}: review_flags.append(f"{eng}: optional PLIP result unavailable; see report.")
            warnings=["Contact list uses nearest atom distances; not a validated H-bond/interaction classifier.","Complex PDB is a coordinate export, not a force-field topology."]
            if pose_check["close_overlap_warning"]: warnings.append("Very short interatomic heavy-atom distance (<1.2 Å); inspect pose for overlap.")
            if not contacts: warnings.append("No receptor contacts within 4 Å; inspect pose.")
            write_json(dest/"pose_geometry_checks.json",pose_check)
            try:
                from meeko import PDBQTMolecule, RDKitMolCreate
                from rdkit import Chem
                m=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(pose.read_text(),skip_typing=True))[0]
                if m is None: raise ValueError("Missing reconstructed ligand")
                w=Chem.SDWriter(str(dest/"best_ligand.sdf")); w.write(m); w.close()
            except Exception as e: warnings.append("Connectivity-preserving SDF export unavailable: "+str(e))
            from .interactions import report as hbond_report, csv_rows
            hbond=hbond_report(rec,pose)
            write_json(dest/"hydrogen_bonds.json",hbond)
            # Write a header even when no geometric candidates pass the filters.
            import csv
            with (dest/"hydrogen_bonds.csv").open("w",newline="") as stream:
                writer=csv.DictWriter(stream,fieldnames=("id","chain","residue","residue_number","protein_atom","ligand_atom","direction","DA_A","HA_A","DHA_deg"))
                writer.writeheader()
                writer.writerows(csv_rows(hbond))
            write_csv(dest/"contacts.csv",contacts)
            write_csv(dest/"poses.csv",subset)
            if eng=="ad4":
                from .native_output import audit
                native=audit(pose.parent)
                write_json(dest/"native_output_audit.json",native)
                if native["status"]!="verified_complete":
                    warnings.append("Native output audit requires review; inspect the original logs and completeness report.")
                    review_flags.append("AutoDock4 best-attempt native output audit requires review.")
                write_csv(dest/"energy_components.csv",[{k:v for k,v in r.items() if k in ("rank","pocket","stage","conformer","score","run","cluster","cluster_rmsd","reference_rmsd","intermolecular","internal","torsional","unbound","vdw_hbond_desolv","electrostatic","ki_reported","temperature_K")} for r in subset])
            write_csv(dest/"best_ligand_xyz.csv",[{"atom":a["atom"],"type":a["element"],"x_A":a["xyz"][0],"y_A":a["xyz"][1],"z_A":a["xyz"][2]} for a in atoms(pose)])
            pocket_best={}
            for row in subset:
                pocket_best.setdefault(row["pocket"],row)
            pocket_ranking=[{"pocket":r["pocket"],"score":r["score"],"source":r["source"],"stage":r["stage"],"center":r["center"],"size":r["size"]} for r in pocket_best.values()]
            write_csv(dest/"pocket_ranking.csv",pocket_ranking)
            stability=convergence(subset,root,config["seed_count"])
            best_group=next((g for g in stability if g["pocket"]==best["pocket"] and g["conformer"]==best["conformer"]),None)
            if best_group:
                if best_group["successful_seeds"]<2: warnings.append("Best pocket/conformer has fewer than two successful screening seeds; repeatability not established.")
                if best_group["score_range"] is not None and best_group["score_range"]>2: warnings.append("Best pocket/conformer screening scores vary by >2 kcal/mol across seeds; heuristic sampling warning.")
                if best_group["max_ordered_pose_rmsd_A"] is not None and best_group["max_ordered_pose_rmsd_A"]>2: warnings.append("Best pocket/conformer screening poses differ by >2 Å direct atom-order RMSD; review alternative poses and symmetry.")

            # A separate conservative sampling candidate, never a replacement for the raw best score.
            recurring=[g for g in stability if g["successful_seeds"]>=2 and g["successful_seeds"]==g["planned_seeds"] and g["score_range"] is not None and g["score_range"]<=2 and g["max_ordered_pose_rmsd_A"] is not None and g["max_ordered_pose_rmsd_A"]<=2]
            repeatable=min(recurring,key=lambda g:g["median_score"]) if recurring else None
            write_json(dest/"repeatability_candidate.json",{"candidate":repeatable,"criteria":"All planned screen seeds completed, at least two; spread <=2 kcal/mol and direct ordered RMSD <=2 Å. Heuristic only; NOT target validation."})
            write_csv(dest/"seed_repeatability.csv",stability)
            write_json(dest/"seed_repeatability.json",stability)
            summary[eng]={"plip":plip,"repeatability":stability,"repeatability_candidate":repeatable,"geometry_checks":pose_check,"best":best,"poses":subset[:config["poses"]],"total_poses":len(subset),"contacts":contacts,"pocket_ranking":pocket_ranking,"warnings":warnings}
        quality_warnings=list(prep_report.get("warnings",[]))+list(ligand_report.get("warnings",[]))+quality["warnings"][1:]
        if len(ligs)<config["conformers"]: quality_warnings.append("Fewer conformers produced than requested (input PDBQT or conformer pruning); actual sampling reported.")
        if config["strategy"]!="manual" and len(boxes)<config["pockets"]: quality_warnings.append("Fewer distinct pockets found than requested.")
        if (root/"pockets"/"p2rank_warning.txt").exists(): quality_warnings.append("P2Rank failed; see p2rank_warning.txt. Geometric candidates are not ML predictions.")
        if config["strategy"]=="auto" and not any(b["source"]=="P2Rank ML" for b in boxes): quality_warnings.append("No P2Rank candidates used; native/geometric search only.")
        if "vina" in summary and "ad4" in summary:
            va,ad=summary["vina"]["best"],summary["ad4"]["best"]
            write_json(results/"cross_engine_comparison.json",{"vina_best_pocket":va["pocket"],"ad4_best_pocket":ad["pocket"],"same_best_candidate_pocket":va["pocket"]==ad["pocket"],"vina_score":va["score"],"ad4_score":ad["score"],"warning":"Scores are from distinct scoring functions; do not average or compare them as calibrated affinities. Pocket agreement is only a sampling observation."})
        if validation["status"]=="review_required" or any(r.get("status")!="evaluated" for r in validation.get("engines",{}).values()): review_flags.append("Reference redocking requested, but one or more results require review.")
        quality_warnings.extend(review_flags)
        write_json(results/"scientific_assessment.json",{"mode":config["mode"],"validation_status":"Not experimentally or target-validated","native_ligand_redocking":validation,"preparation_warnings":quality_warnings,"attempts":attempts,"repeatability":{e:r["repeatability"] for e,r in summary.items()}})
        write_json(results/"summary.json",{"mode":config["mode"],"reference_validation":validation,"structure_quality":quality,"engines":summary,"failures":failed,"pockets":boxes,"warnings":["Docking scores are model estimates, not experimental affinities.","Reported best is best sampled within tested boxes, not a guaranteed global minimum.","Engine scores are ranked independently.","Repeated-seed agreement measures search repeatability only; not predictive accuracy.",*quality_warnings]})
        if not summary: raise ValueError("All docking attempts failed. Review execution logs.")
        update("Complete with warnings" if failed or review_flags else "Complete",100,"Results saved.",status="partial" if failed or review_flags else "complete")
    except Exception as e:
        (root/"error_trace.txt").write_text(traceback.format_exc())
        update("Failed",state["progress"],str(e),status="failed")
        sys.exit(1)
if __name__=="__main__": main(sys.argv[1])
