"""Bounded search presets; nominal sampling effort, not accuracy guarantees."""
from collections import defaultdict
import math, statistics
from pathlib import Path
import numpy as np
from .science import atoms

PRESETS = {
    "quick": dict(pockets=3, exhaustiveness=8, conformers=1, seed_count=1, ad4_runs=10, refine=False),
    "standard": dict(pockets=5, exhaustiveness=32, conformers=1, seed_count=2, ad4_runs=20, refine=True),
    "advanced": dict(pockets=10, exhaustiveness=64, conformers=2, seed_count=2, ad4_runs=30, refine=True),
    "research": dict(pockets=10, exhaustiveness=64, conformers=3, seed_count=3, ad4_runs=50, refine=True),
}

def resolve(settings):
    s = dict(settings)
    mode = s.setdefault("mode", "custom")
    if mode not in {*PRESETS, "custom"}:
        raise ValueError("Invalid docking mode")
    s.setdefault("seed_count", 1)
    s.setdefault("preserve_geometry", True)
    s.setdefault("protein_only", True)
    s.setdefault("auto_hetero", True)
    if mode in PRESETS:
        s.update(PRESETS[mode])
    return s

def seed_for(base, index, refinement=False):
    return 1 + ((int(base)-1 + 104729*index + (7919 if refinement else 0)) % 2147483000)

def _pose_distance(a, b):
    aa = [x for x in atoms(a) if x["element"].upper() not in {"H","HD","HS"}]
    bb = [x for x in atoms(b) if x["element"].upper() not in {"H","HD","HS"}]
    if not aa or [(x["atom"],x["element"]) for x in aa] != [(x["atom"],x["element"]) for x in bb]:
        return None
    return round(float(np.sqrt(np.mean(np.sum((np.array([x["xyz"] for x in aa])-np.array([x["xyz"] for x in bb]))**2,axis=1)))),3)

def convergence(rows, root, planned_seeds):
    """Independent screen-seed statistics per same pocket and input conformer.
    RMSD is direct fixed-frame atom-order RMSD, not symmetry-corrected."""
    groups = defaultdict(dict)
    for row in rows:
        if row["stage"] != "screen":
            continue
        by_seed = groups[row["pocket"],row["conformer"]]
        if row["seed"] not in by_seed or row["score"] < by_seed[row["seed"]]["score"]:
            by_seed[row["seed"]] = row
    out=[]
    for (pocket,conformer), by_seed in sorted(groups.items()):
        vals=list(by_seed.values())
        vals.sort(key=lambda x:x["score"])
        scores=[r["score"] for r in vals]
        distances=[]
        for other in vals[1:]:
            try: d=_pose_distance(Path(root)/vals[0]["file"],Path(root)/other["file"])
            except (ValueError,OSError): d=None
            if d is not None: distances.append(d)
        out.append({"pocket":pocket,"conformer":conformer,"successful_seeds":len(vals),"planned_seeds":planned_seeds,
                    "best_score":min(scores),"median_score":round(statistics.median(scores),3),
                    "score_range":round(max(scores)-min(scores),3) if len(scores)>1 else None,
                    "max_ordered_pose_rmsd_A":max(distances) if len(distances)==len(vals)-1 and distances else None,
                    "interpretation":"Single seed; repeatability not measured" if len(vals)==1 else "Sampling repeatability only; not binding affinity validation"})
    return out
