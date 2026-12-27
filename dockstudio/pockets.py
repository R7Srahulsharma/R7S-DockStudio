from pathlib import Path
import csv, shutil, itertools
import numpy as np
from scipy.spatial import cKDTree
from .science import coords, make_box, center_size

def discover(rec,ligands,dest,settings,run):
    dest.mkdir(exist_ok=True)
    receptor=coords(rec); ligdiam=max(float(np.linalg.norm(np.ptp(coords(p),axis=0))) for p in ligands)
    size=max(18.,ligdiam+10)
    if size>44: raise ValueError("Ligand is too large for alpha automatic box settings. Use an expert workflow.")
    limit=settings["pockets"]; strategy=settings["strategy"]; boxes=[]
    def add(c,s,source,score=None):
        if len(boxes)>=limit or any(np.linalg.norm(np.array(c)-b["center"])<5 for b in boxes): return
        boxes.append(make_box(c,s,source,f"P{len(boxes)+1:02d}",score))
    if strategy=="manual":
        return [make_box(settings["center"],settings["size"],"manual","P01")]
    if strategy in ("auto","native"):
        for p in sorted(rec.parent.glob("native_*.pdb")):
            c,s=center_size(coords(p),padding=max(6,ligdiam/2))
            add(c,np.minimum(s,44),"removed hetero group: "+p.name)
        if strategy=="native":
            if not boxes: raise ValueError("Native-site strategy needs explicitly removed native ligand from receptor PDB.")
            return boxes
    if strategy=="auto" and shutil.which("prank"):
        try:
            clean=rec.parent/"receptor_cleaned.pdb"
            run(["prank","predict","-f",str(clean.resolve()),"-o",str((dest/"p2rank").resolve()),"-threads",str(settings["cpu"]),"-visualizations","0"],dest,"p2rank.log")
            files=list((dest/"p2rank").rglob("*_predictions.csv"))
            if not files: raise ValueError("No P2Rank predictions file")
            with files[0].open() as f:
                for row in csv.DictReader(f,skipinitialspace=True):
                    row={k.strip():v.strip() for k,v in row.items() if k and v}
                    add([float(row["center_"+a]) for a in "xyz"],[size]*3,"P2Rank ML",float(row["score"]))
        except Exception as exc:
            (dest/"p2rank_warning.txt").write_text(str(exc))
    if len(boxes)<limit:
        # Bounded geometric screening: points near several receptor atoms but not inside atoms.
        # This is not a trained pocket model; not exhaustive coverage.
        low,high=receptor.min(0),receptor.max(0)
        step=max(4.0,float(max(high-low))/45)
        axes=[np.arange(lo-2,hi+3,step) for lo,hi in zip(low,high)]
        points=np.asarray(list(itertools.product(*axes)))
        tree=cKDTree(receptor); nearest,_=tree.query(points)
        candidates=points[(nearest>=2.5)&(nearest<=6)]
        if len(candidates):
            density=tree.query_ball_point(candidates,8,return_length=True)
            for j in np.argsort(-density):
                add(candidates[j],[size]*3,"geometric candidate (not ML)")
                if len(boxes)>=limit: break
    if not boxes:
        c,s=center_size(receptor,padding=4)
        add(c,np.minimum(s,44),"central search region (limited coverage)")
    return boxes
