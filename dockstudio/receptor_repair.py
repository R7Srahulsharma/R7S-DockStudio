"""Repair only missing heavy side-chain atoms, retaining exact original records."""
import io, json, math, os, sys
from collections import defaultdict
from pathlib import Path

AA=set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
BACKBONE={"N","CA","C","O"}
def rk(l): return (l[21].strip(),l[22:26].strip(),l[26].strip(),l[17:20].strip())
def ak(l): return rk(l)+(l[12:16].strip(),)
def xyz(l): return tuple(float(l[i:i+8]) for i in (30,38,46))

def repair(source,destination,report_path,seed,cpu):
    os.environ["OPENMM_CPU_THREADS"]=str(cpu)
    import openmm
    from openmm.app import PDBFile
    from pdbfixer import PDBFixer
    source,destination,report_path=map(Path,(source,destination,report_path))
    report={"status":"checking","added_atoms":[],"seed":seed,"cpu_threads":cpu,
            "warnings":["Only standard heavy side chains are modeled; no backbone, missing residue or terminal inference. Original atom coordinates preserved. Rebuilt geometry and nearby metal sites require review."]}
    def save(): report_path.write_text(json.dumps(report,indent=2)+"\n")
    try:
        lines=source.read_text().splitlines()
        original={}; present=defaultdict(set)
        for line in lines:
            if line.startswith(("ATOM  ","HETATM")):
                k=ak(line)
                if k in original: raise ValueError("Duplicate atom identifier: "+str(k))
                original[k]=line
                if line.startswith("ATOM  ") and k[3] in AA: present[k[:4]].add(k[4])
        fixer=PDBFixer(filename=str(source),platform=openmm.Platform.getPlatformByName("CPU"))
        fixer.findMissingResidues(); fixer.missingResidues={}
        fixer.findMissingAtoms(); fixer.missingTerminals={}
        expected=set(); selected={}
        for res,missing in fixer.missingAtoms.items():
            key=(res.chain.id.strip(),str(res.id).strip(),res.insertionCode.strip(),res.name)
            if key not in present: continue
            names={a.name for a in missing}
            if not BACKBONE<=present[key] or names&BACKBONE: raise ValueError("Missing backbone: "+str(key))
            selected[res]=missing
            expected.update(key+(name,) for name in names)
        fixer.missingAtoms=selected
        report["requested_atoms"]=[list(k) for k in sorted(expected)];save()
        if not expected: raise ValueError("No safely repairable missing standard side-chain atoms.")
        fixer.addMissingAtoms(seed=seed)
        buf=io.StringIO()
        PDBFile.writeFile(fixer.topology,fixer.positions,buf,keepIds=True)
        generated={}
        for l in buf.getvalue().splitlines():
            if l.startswith(("ATOM  ","HETATM")):
                k=ak(l)
                if k in generated: raise ValueError("Duplicate modeled atom identifier: "+str(k))
                generated[k]=l
        additions=defaultdict(list)
        for k in sorted(expected):
            if k in original or k not in generated: raise ValueError("Cannot map modeled atom: "+str(k))
            l=generated[k]; point=xyz(l)
            if not all(math.isfinite(x) for x in point): raise ValueError("Invalid modeled coordinate")
            for name in BACKBONE:
                k2=k[:4]+(name,)
                if k2 not in generated or math.dist(xyz(original[k2]),xyz(generated[k2]))>0.02: raise ValueError("Backbone identity or position changed: "+str(k2))
            additions[k[:4]].append(l)
            report["added_atoms"].append({"chain":k[0],"number":k[1],"insertion_code":k[2],"residue":k[3],"atom":k[4],"xyz_A":point})
        last={rk(l):i for i,l in enumerate(lines) if l.startswith(("ATOM  ","HETATM"))}
        serial=max(int(l[6:11]) for l in original.values())
        result=[]
        for i,l in enumerate(lines):
            result.append(l)
            if l.startswith(("ATOM  ","HETATM")) and last[rk(l)]==i:
                for new in additions.get(rk(l),[]):
                    serial+=1
                    if serial>99999: raise ValueError("PDB serial limit exceeded")
                    result.append("ATOM  "+f"{serial:5d}"+new[11:])
        destination.write_text("\n".join(result)+"\n")
        report.update(status="repaired",added_atom_count=len(report["added_atoms"]));save()
        print("Modeled",report["added_atom_count"],"side-chain atoms")
    except Exception as e:
        report.update(status="failed",error=str(e));save();raise

if __name__=="__main__":
    repair(*sys.argv[1:4],int(sys.argv[4]),int(sys.argv[5]))
