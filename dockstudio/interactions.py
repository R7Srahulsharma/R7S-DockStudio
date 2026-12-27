"""Conservative geometric H-bond candidates from explicit PDBQT atom types.
Not a chemical or experimental validation of a binding pose.
"""
import numpy as np
from scipy.spatial import cKDTree
from .science import atoms

CRITERIA = {"max_DA_A":3.5,"max_HA_A":2.5,"min_DHA_deg":120}
ACCEPTORS = {"OA", "NA", "SA"}
DONORS = {"N","NA","O","OA","S","SA"}
POLAR_H = {"HD","HS"}

def typed(a): return a["element"]  # AD atom types are case-sensitive (Na is sodium, NA acceptor nitrogen).

def identify_donors(aa, receptor=False):
    heavy=[a for a in aa if typed(a) in DONORS]
    hs=[a for a in aa if typed(a) in POLAR_H]
    if not heavy or not hs: return [],len(hs)
    tree=cKDTree([a["xyz"] for a in heavy])
    donors=[]
    for h in hs:
        candidates=[]
        for i in tree.query_ball_point(h["xyz"],1.55):
            d=heavy[i]
            if receptor and any(d[k]!=h[k] for k in ("chain","resnum","res")): continue
            dist=np.linalg.norm(np.array(d["xyz"])-h["xyz"])
            if .65<=dist<=(1.55 if typed(d).startswith("S") else 1.30):
                candidates.append((float(dist),i))
        candidates.sort()
        if not candidates or (len(candidates)>1 and candidates[1][0]-candidates[0][0]<.12): continue
        donors.append((candidates[0][1],heavy[candidates[0][1]],h))
    return donors,len(hs)

def label(a): return {k:a[k] for k in ("atom","res","chain","resnum","element","xyz")}

def calculate(receptor,ligand):
    rd,rh=identify_donors(receptor,True)
    ld,lh=identify_donors(ligand)
    ra=[a for a in receptor if typed(a) in ACCEPTORS]
    la=[a for a in ligand if typed(a) in ACCEPTORS]
    hits={}
    for direction,ds,acceptors in (("protein → ligand",rd,la),("ligand → protein",ld,ra)):
        if not ds or not acceptors: continue
        tree=cKDTree([a["xyz"] for a in acceptors])
        for di,d,h in ds:
            dv,hv=np.array(d["xyz"]),np.array(h["xyz"])
            for ai in tree.query_ball_point(dv,CRITERIA["max_DA_A"]):
                a=acceptors[ai]; av=np.array(a["xyz"])
                da=float(np.linalg.norm(dv-av)); ha=float(np.linalg.norm(hv-av))
                if not .1<ha<=CRITERIA["max_HA_A"] or da<.1: continue
                angle=float(np.degrees(np.arccos(np.clip(np.dot(dv-hv,av-hv)/(np.linalg.norm(dv-hv)*ha),-1,1))))
                if angle<CRITERIA["min_DHA_deg"]: continue
                key=(direction,di,ai)
                row={"direction":direction,"donor":label(d),"hydrogen":label(h),"acceptor":label(a),
                     "protein":label(d if direction.startswith("protein") else a),
                     "ligand":label(a if direction.startswith("protein") else d),
                     "DA_A":round(da,3),"HA_A":round(ha,3),"DHA_deg":round(angle,1)}
                if key not in hits or (row["HA_A"],-row["DHA_deg"])<(hits[key]["HA_A"],-hits[key]["DHA_deg"]): hits[key]=row
    bonds=sorted(hits.values(),key=lambda x:(x["DA_A"],x["HA_A"]))
    for i,b in enumerate(bonds,1): b["id"]=i
    warnings=["Geometric candidates only; PDBQT atom typing, donor assignment, protonation and flexible hydrogen placement may change the count. Vina output hydrogen positions are not optimized; verify with chemically prepared structures before publication."]
    for name,ds,n,acc in (("Receptor",rd,rh,ra),("Ligand",ld,lh,la)):
        if not n: warnings.append(name+" has no explicit HD/HS polar hydrogens; donor coverage may be incomplete.")
        elif len(ds)<n: warnings.append(f"{name}: {n-len(ds)} polar hydrogens could not be confidently assigned to a donor.")
        if not acc: warnings.append(name+" has no supported OA/NA/SA acceptor types.")
    return {"count":len(bonds),"bonds":bonds,"criteria":CRITERIA,"warnings":warnings,
            "coverage":{"receptor_polar_h":rh,"ligand_polar_h":lh,"receptor_assigned_h":len(rd),"ligand_assigned_h":len(ld),"receptor_acceptors":len(ra),"ligand_acceptors":len(la)}}

def report(receptor,pose): return calculate(atoms(receptor),atoms(pose))

def csv_rows(result):
    for b in result["bonds"]:
        p,l=b["protein"],b["ligand"]
        yield {"id":b["id"],"chain":p["chain"],"residue":p["res"],"residue_number":p["resnum"],"protein_atom":p["atom"],"ligand_atom":l["atom"],"direction":b["direction"],"DA_A":b["DA_A"],"HA_A":b["HA_A"],"DHA_deg":b["DHA_deg"]}
