"""Audit actual AutoDock4/AutoGrid output; never synthesize or rewrite raw engine logs."""
from pathlib import Path
import re
from .science import extract_ad4, ad4_clusters, digest

def params(path):
    rows={}
    if Path(path).is_file():
        for line in Path(path).read_text(errors="replace").splitlines():
            words=line.split("#",1)[0].split()
            if words: rows.setdefault(words[0],[]).append(words[1:])
    return rows

def first(rows,key,default=None):
    return rows.get(key,[[default]])[0][0] if rows.get(key) and rows[key][0] else default

def audit(directory, hashes=False):
    d=Path(directory); dlg=d/"ligand.dlg"; text=dlg.read_text(errors="replace") if dlg.is_file() else ""
    dpf=params(d/"ligand.dpf"); gpf=params(d/"receptor.gpf")
    required={"receptor.pdbqt","ligand.pdbqt","receptor.gpf","ligand.dpf","receptor.glg","ligand.dlg","receptor.maps.fld","receptor.maps.xyz","receptor.e.map","receptor.d.map"}
    for rows,key in [(dpf,"map"),(dpf,"elecmap"),(dpf,"desolvmap"),(dpf,"fld"),(gpf,"map"),(gpf,"elecmap"),(gpf,"dsolvmap"),(gpf,"gridfld")]:
        for values in rows.get(key,[]):
            if values and Path(values[0]).name==values[0]: required.add(values[0])
    # Parse the original native DLG, with no synthetic scores or rows.
    poses=[]; clusters=[]; ranking=[]; warnings=[]
    if text:
        try: poses=extract_ad4(dlg)
        except (ValueError,OSError) as e: warnings.append(str(e))
        clusters,ranking=ad4_clusters(dlg)
    seed_by_run={int(m[1]):[int(m[2]),int(m[3])] for m in re.finditer(r"(?m)^\s*Run:\s*(\d+)\s+Seed:\s*(\d+)\s+(\d+)",text)}
    rank_by_run={r["run"]:r for r in ranking}
    run_rows=[]
    for p in poses:
        r={k:v for k,v in p.items() if k!="text"}
        if p.get("run") in rank_by_run: r.update(rank_by_run[p["run"]])
        r["run_seed"]=seed_by_run.get(p.get("run"))
        run_rows.append(r)
    requested=first(dpf,"ga_run")
    try: requested=int(requested)
    except (TypeError,ValueError): requested=None
    ids={x["run"] for x in poses if x.get("run") is not None}
    rank_ids={x["run"] for x in ranking}
    missing=[]; files=[]
    for f in sorted(required):
        path=d/f
        if not path.is_file() or not path.stat().st_size: missing.append(f); continue
        item={"name":f,"bytes":path.stat().st_size}
        if hashes or f in {"ligand.dlg","ligand.dpf","receptor.gpf","receptor.glg"}: item["sha256"]=digest(path)
        files.append(item)
    success=bool(re.search(r"(?im)^\s*autodock4:\s*Successful Completion\b",text))
    glg=d/"receptor.glg"
    grid_success=bool(glg.is_file() and re.search(r"(?im)^\s*autogrid4:\s*Successful Completion\b",glg.read_text(errors="replace")))
    if not success: warnings.append("AutoDock4 successful-completion marker missing.")
    if not grid_success: warnings.append("AutoGrid4 successful-completion marker missing.")
    if missing: warnings.append("Missing or empty required native files: "+", ".join(missing))
    if requested is None: warnings.append("Planned GA run count unavailable.")
    if requested is not None and (ids!=set(range(1,requested+1)) or len(poses)!=requested): warnings.append("Recovered scored pose runs do not match requested GA runs.")
    if requested is not None and (rank_ids!=set(range(1,requested+1)) or len(ranking)!=requested or sum(x["population"] for x in clusters)!=requested): warnings.append("Native clustering/ranking totals do not match requested GA runs.")
    if requested is not None and set(seed_by_run)!=set(range(1,requested+1)): warnings.append("Some native per-run seed records were not recovered.")
    if not poses: warnings.append("No scored DOCKED records recovered.")
    if len(re.findall(r"(?m)^DOCKED:\s+MODEL\b",text))!=len(re.findall(r"(?m)^DOCKED:\s+ENDMDL\b",text)):
        warnings.append("DOCKED MODEL/ENDMDL record counts differ.")
    for p in poses:
        r=rank_by_run.get(p.get("run"))
        if r and abs(r["binding_energy"]-p["score"])>.011:
            warnings.append(f"Score mismatch for native run {p['run']} between pose and ranking table.")
    if clusters and ranking:
        from collections import Counter
        population=Counter(r["cluster"] for r in ranking)
        if any(population[x["cluster"]]!=x["population"] for x in clusters) or set(population)!={x["cluster"] for x in clusters}: warnings.append("Native cluster membership counts do not agree with histogram.")
    components=["ki_reported","intermolecular","vdw_hbond_desolv","electrostatic","internal","torsional","unbound"]
    missing_components=[{"run":r.get("run"),"missing":[k for k in components if k not in r]} for r in poses if any(k not in r for k in components)]
    if missing_components: warnings.append("Some native run energy/Ki fields were not recovered; inspect original log.")
    return {"status":"verified_complete" if not warnings else "review_required","scope":"Native output integrity and parser coverage only; not validation of binding accuracy.",
            "requested_runs":requested,"recovered_runs":len(ids),"recovered_pose_records":len(poses),"ranked_runs":len(rank_ids),
            "cluster_population":sum(x["population"] for x in clusters),"cluster_count":len(clusters),
            "completion_marker":success,"grid_completion_marker":grid_success,"write_all":"write_all" in dpf,"outlev":first(dpf,"outlev"),
            "parameters":{"ga_run":requested,"ga_num_evals":first(dpf,"ga_num_evals"),"rmstol":first(dpf,"rmstol"),"seed":dpf.get("seed",[[]])[0],"spacing":first(gpf,"spacing"),"npts":gpf.get("npts",[[]])[0],"gridcenter":gpf.get("gridcenter",[[]])[0]},
            "missing_run_energy_fields":missing_components,"files":files,"missing":missing,"warnings":warnings,"clusters":clusters,"rankings":ranking,
            "runs":sorted(run_rows,key=lambda r:(r.get("run") is None,r.get("run") or 0))}
