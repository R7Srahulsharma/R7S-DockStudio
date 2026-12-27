"""Scientific I/O and geometry. No synthetic docking scores."""
from pathlib import Path
import csv, json, math, re, hashlib
import numpy as np
from scipy.spatial import cKDTree

def write_json(path, data):
    path = Path(path)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(data, indent=2, allow_nan=False))
    temp.replace(path)

def write_csv(path, rows):
    with Path(path).open("w", newline="") as f:
        if rows:
            w = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
            w.writeheader()
            w.writerows(rows)

def atom_lines(path):
    return [l for l in Path(path).read_text(errors="replace").splitlines() if l.startswith(("ATOM  ", "HETATM"))]

def atoms(path):
    out = []
    for l in atom_lines(path):
        try:
            xyz = [float(l[i:i+8]) for i in (30,38,46)]
            if not all(math.isfinite(x) for x in xyz): raise ValueError()
        except ValueError:
            raise ValueError(f"Invalid coordinate in {Path(path).name}: {l[:54]}")
        t = l.split()[-1] if str(path).lower().endswith(".pdbqt") else l[76:78].strip()
        out.append(dict(xyz=xyz, atom=l[12:16].strip(), res=l[17:20].strip(), chain=l[21:22].strip(), resnum=l[22:27].strip(), element=t))
    if not out: raise ValueError(f"No atoms in {Path(path).name}")
    return out

def pdb_lines(path):
    # PDBQT partial charges and types must not be copied into PDB element fields.
    types = {"A":"C","OA":"O","NA":"N","SA":"S","HD":"H","HS":"H"}
    output = []
    for l in atom_lines(path):
        el=l.split()[-1] if str(path).endswith(".pdbqt") else l[76:78].strip()
        el=types.get(el,el)
        if not re.fullmatch(r"[A-Za-z]{1,2}",el):
            el=re.sub(r"[^A-Za-z]","",l[12:16])[:1] or "C"
        output.append(l[:66].ljust(76)+el[:2].rjust(2))
    return output

def coords(path):
    return np.asarray([a["xyz"] for a in atoms(path)])

def center_size(xyz, padding=6.0, minimum=18.0):
    lo,hi=xyz.min(0),xyz.max(0)
    return ((lo+hi)/2).round(3).tolist(), np.maximum(hi-lo+2*padding,minimum).round(3).tolist()

def grid_npts(size, spacing=.375):
    if not .1 <= spacing <= 1: raise ValueError("Unsupported grid spacing")
    ns=[max(2, 2*math.ceil(float(s)/spacing/2)) for s in size]
    if max(ns)>126: raise ValueError("AutoGrid box exceeds 126 intervals; split search or select a smaller box.")
    return ns

def make_box(center,size,source,pid,score=None):
    return dict(id=pid,source=source,center=[round(float(x),3) for x in center],size=[round(float(x),3) for x in size],pocket_score=score)

def nearby_residues(receptor, ligand_xyz, cutoff=4.0):
    aa=atoms(receptor)
    d,_=cKDTree(np.array(ligand_xyz)).query([a["xyz"] for a in aa])
    res={}
    for a,dist in zip(aa,d):
        if a["element"] in ("H","HD","HS") or dist>cutoff: continue
        key=(a["chain"],a["resnum"],a["res"])
        if key not in res or dist<res[key]["distance_A"]:
            res[key]=dict(chain=key[0],residue_number=key[1],residue=key[2],distance_A=round(float(dist),3),protein_atom=a["atom"])
    return sorted(res.values(),key=lambda a:a["distance_A"])

def extract_vina(path):
    poses=[]; lines=[]; score=None; rms=None
    def finish():
        if score is not None and any(l.startswith(("ATOM  ","HETATM")) for l in lines):
            poses.append(dict(score=score,rmsd_lb=rms[0],rmsd_ub=rms[1],text="\n".join(lines)+"\n"))
    for l in Path(path).read_text().splitlines():
        if l.startswith("MODEL"):
            finish(); lines=[]; score=None; rms=None
        elif l.startswith("ENDMDL"):
            finish(); lines=[]; score=None; rms=None
        else:
            lines.append(l)
            m=re.match(r"REMARK VINA RESULT:\s*([-+\d.]+)\s+([-+\d.]+)\s+([-+\d.]+)",l)
            if m: score=float(m[1]); rms=[float(m[2]),float(m[3])]
    finish()
    if not poses: raise ValueError("Vina output has no parseable scored poses")
    return poses

def extract_ad4(path):
    poses=[]; lines=[]; score=None; run=None; extra={}
    def finish():
        if score is not None and any(l.startswith(("ATOM  ","HETATM")) for l in lines):
            poses.append(dict(score=score,run=run,text="\n".join(lines)+"\n",**extra))
    for raw in Path(path).read_text(errors="replace").splitlines():
        if not raw.startswith("DOCKED:"): continue
        l=raw[8:] # DOCKED: plus one space
        if l.startswith("MODEL"):
            finish(); lines=[]; score=None; run=None; extra={}
        elif l.startswith("ENDMDL"):
            finish(); lines=[]; score=None; run=None; extra={}
        else:
            lines.append(l)
            m=re.search(r"Estimated Free Energy of Binding\s*=\s*([-+\d.]+)",l)
            if m: score=float(m[1])
            m=re.search(r"\bRun\s*=\s*(\d+)",l)
            if m: run=int(m[1])
            for label,key in [("Final Intermolecular Energy","intermolecular"),("Final Total Internal Energy","internal"),("Torsional Free Energy","torsional"),(r"Unbound System's Energy(?:\s*\[=\(2\)\])?","unbound"),(r"vdW \+ Hbond \+ desolv Energy","vdw_hbond_desolv"),("Electrostatic Energy","electrostatic")]:
                m=re.search(label+r"\s*=\s*([-+\d.]+)",l)
                if m: extra[key]=float(m[1])
            m=re.search(r"Estimated Inhibition Constant, Ki\s*=\s*([^\s]+)\s*([^\s]+)",l)
            if m: extra["ki_reported"]=m[1]+" "+m[2]
            t=re.search(r"Temperature\s*=\s*([\d.]+)\s*K",l)
            if t: extra["temperature_K"]=float(t[1])
    finish()
    if not poses: raise ValueError("AutoDock DLG has no parseable scored poses")
    return poses

def digest(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for data in iter(lambda:f.read(1024*1024),b""): h.update(data)
    return h.hexdigest()

def ad4_clusters(path):
    """Read AutoDock4's native clustering histogram and RMSD ranking table."""
    clusters=[]; rankings=[]
    for l in Path(path).read_text(errors="replace").splitlines():
        m=re.match(r"\s*(\d+)\s*\|\s*(-?[\d.]+)\s*\|\s*(\d+)\s*\|\s*(-?[\d.]+)\s*\|\s*(\d+)\s*\|",l)
        if m: clusters.append(dict(cluster=int(m[1]),lowest_energy=float(m[2]),best_run=int(m[3]),mean_energy=float(m[4]),population=int(m[5])))
        m=re.match(r"\s*(\d+)\s+(\d+)\s+(\d+)\s+(-?[\d.]+)\s+([\d.]+)\s+([\d.]+)\s+RANKING",l)
        if m: rankings.append(dict(cluster=int(m[1]),subrank=int(m[2]),run=int(m[3]),binding_energy=float(m[4]),cluster_rmsd=float(m[5]),reference_rmsd=float(m[6])))
    return clusters,rankings
