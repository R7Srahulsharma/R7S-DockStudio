"""Optional local PLIP CLI integration. Never substitutes fabricated interactions."""
from pathlib import Path
import shutil
from xml.etree import ElementTree as ET
from .science import write_json,write_csv

def parse(path, chain="Z", position="1"):
    root=ET.parse(path).getroot()
    matches=[]
    for site in root.iter("bindingsite"):
        ids=site.find("identifiers")
        if ids is not None and ids.findtext("hetid")=="LIG" and ids.findtext("chain","").strip()==chain.strip() and ids.findtext("position","").strip()==str(position):
            matches.append(site)
    if len(matches)!=1: raise ValueError("Expected exactly one PLIP binding site matching exported LIG chain/residue; inspect raw XML.")
    rows=[]; counts={}
    interactions=matches[0].find("interactions")
    if interactions is not None:
        for group in interactions:
            counts[group.tag]=len(group)
            for record in group:
                row={"type":record.tag,"id":record.get("id","")}
                for field in ("resnr","restype","reschain","dist","dist_h-a","dist_d-a","don_angle","angle","centdist","ligcarbonidx","protcarbonidx","donoridx","acceptoridx","protisdon"):
                    val=record.findtext(field)
                    if val is not None: row[field]=val
                rows.append(row)
    return {"status":"evaluated","counts":counts,"interactions":rows,"scope":"Independent PLIP predictions from exported PDB; ligand bond order, protonation, waters and metals may be inferred or absent; manually review before publication."}

def run_plip(complex_path,dest,run,chain,position="1"):
    dest=Path(dest); dest.mkdir(exist_ok=True)
    exe=shutil.which("plip")
    result={"status":"unavailable","reason":"Install PLIP in an isolated environment and make the plip command available in DockStudio's PATH. No change to MD environment is necessary."}
    if exe:
        try:
            run([exe,"-f",str(Path(complex_path).resolve()),"-x","-t","-o",str(dest.resolve())],dest,"plip_stdout.txt")
            xml=sorted(dest.glob("*.xml"))
            if len(xml)!=1: raise ValueError("Expected one PLIP XML report.")
            result=parse(xml[0],chain,position)
            result["raw_xml"]=xml[0].name
            if result["interactions"]: write_csv(dest/"interactions.csv",result["interactions"])
        except Exception as e: result={"status":"review_required","reason":str(e)[:2000]}
    write_json(dest/"plip_summary.json",result)
    return result
