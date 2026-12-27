"""Native engine adapters. AutoDock4 uses the GPF/DPF workflow, never Vina scoring."""
from pathlib import Path
import re, sys, shutil, importlib.metadata as md
from .science import grid_npts, coords, atom_lines, extract_vina, extract_ad4, write_json, write_csv, ad4_clusters

def capabilities():
    def pkg(n):
        try: return md.version(n)
        except md.PackageNotFoundError: return None
    return {"vina":shutil.which("vina") or pkg("vina"), "autodock4":shutil.which("autodock4"), "autogrid4":shutil.which("autogrid4"), "meeko":pkg("meeko"), "rdkit":pkg("rdkit"), "p2rank":shutil.which("prank"),"gemmi":pkg("gemmi"),"openmm":pkg("openmm"),"pdbfixer":pkg("pdbfixer"),"plip":shutil.which("plip")}

def types(path):
    ts=sorted(set(l.split()[-1] for l in atom_lines(path)))
    if not ts or any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9]{0,3}",t) for t in ts):
        raise ValueError("Invalid PDBQT atom types")
    return ts

def ad4_params(directory,box,seed,runs,evals,spacing=.375, complete_output=True):
    nr=grid_npts(box["size"],spacing)
    receptor=types(directory/"receptor.pdbqt")
    lig=types(directory/"ligand.pdbqt")
    maps=[f"map receptor.{t}.map" for t in lig]
    c=" ".join(map(str,box["center"]))
    gpf=["npts "+" ".join(map(str,nr)),"gridfld receptor.maps.fld",f"spacing {spacing}",
         "receptor_types "+" ".join(receptor),"ligand_types "+" ".join(lig),"receptor receptor.pdbqt",
         "gridcenter "+c,"smooth 0.5",*maps,"elecmap receptor.e.map","dsolvmap receptor.d.map","dielectric -0.1465"]
    (directory/"receptor.gpf").write_text("\n".join(gpf)+"\n")
    about=" ".join(f"{x:.3f}" for x in coords(directory/"ligand.pdbqt").mean(0))
    dpf=["autodock_parameter_version 4.2","outlev 1","intelec",f"seed {seed} {seed+1}",
         "ligand_types "+" ".join(lig),"fld receptor.maps.fld",*maps,"elecmap receptor.e.map","desolvmap receptor.d.map",
         "move ligand.pdbqt","about "+about,"tran0 random","quaternion0 random","dihe0 random","rmstol 2.0",
         "ga_pop_size 150",f"ga_num_evals {evals}","ga_num_generations 27000","ga_elitism 1","ga_mutation_rate 0.02",
         "ga_crossover_rate 0.8","ga_window_size 10","ga_cauchy_alpha 0.0","ga_cauchy_beta 1.0","set_ga",
         "sw_max_its 300","sw_max_succ 4","sw_max_fail 4","sw_rho 1.0","sw_lb_rho 0.01","ls_search_freq 0.06",
         "set_psw1","unbound_model bound",*(["write_all"] if complete_output else []),f"ga_run {runs}","analysis"]
    (directory/"ligand.dpf").write_text("\n".join(dpf)+"\n")
    return {**box,"npts":nr,"spacing":spacing,"size":[round(n*spacing,4) for n in nr]}

def dock(engine,directory,rec,lig,box,settings,run):
    directory.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(rec,directory/"receptor.pdbqt")
    shutil.copyfile(lig,directory/"ligand.pdbqt")
    seed=settings["seed"]
    if engine=="vina":
        config={**{f"center_{a}":v for a,v in zip("xyz",box["center"])},**{f"size_{a}":v for a,v in zip("xyz",box["size"])},
                "exhaustiveness":settings["exhaustiveness"],"cpu":settings["cpu"],"num_modes":settings["poses"],"energy_range":5,"seed":seed}
        (directory/"config.txt").write_text("\n".join(f"{k} = {v}" for k,v in config.items())+"\n")
        write_json(directory/"grid.json",box)
        exe=shutil.which("vina")
        cmd=[exe,"--receptor","receptor.pdbqt","--ligand","ligand.pdbqt","--config","config.txt","--out","vina_out.pdbqt"] if exe else [sys.executable,str(Path(__file__).with_name("vina_worker.py"))]
        run(cmd,directory,"vina_log.txt")
        return box,extract_vina(directory/"vina_out.pdbqt")
    box=ad4_params(directory,box,seed,settings["ad4_runs"],settings["ad4_evals"],complete_output=settings.get("ad4_complete_output",True))
    write_json(directory/"grid.json",box)
    run(["autogrid4","-p","receptor.gpf","-l","receptor.glg"],directory,"autogrid_stdout.txt")
    required=["receptor.glg","receptor.maps.fld","receptor.maps.xyz","receptor.e.map","receptor.d.map"]+[f"receptor.{t}.map" for t in types(directory/"ligand.pdbqt")]
    absent=[f for f in required if not (directory/f).is_file() or not (directory/f).stat().st_size]
    if absent: raise ValueError("AutoGrid output incomplete: "+", ".join(absent))
    run(["autodock4","-p","ligand.dpf","-l","ligand.dlg"],directory,"autodock_stdout.txt")
    poses=extract_ad4(directory/"ligand.dlg")
    clusters,rankings=ad4_clusters(directory/"ligand.dlg")
    if clusters: write_csv(directory/"cluster_histogram.csv",clusters)
    if rankings: write_csv(directory/"cluster_ranking.csv",rankings)
    by_run={r["run"]:r for r in rankings}
    for p in poses:
        r=by_run.get(p.get("run"))
        if r: p.update(cluster=r["cluster"],cluster_rmsd=r["cluster_rmsd"],reference_rmsd=r["reference_rmsd"])
    from .native_output import audit
    write_json(directory/"native_output_audit.json",audit(directory))
    return box,poses
