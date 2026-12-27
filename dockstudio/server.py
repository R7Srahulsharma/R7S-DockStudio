"""Loopback-only local app; files are stored under DOCKSTUDIO_DATA."""
import asyncio, json, os, re, sys, uuid, subprocess, signal, zipfile, tempfile, threading, time, shutil
from pathlib import Path
from fastapi import FastAPI, HTTPException, UploadFile, File, Form, Request
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from starlette.background import BackgroundTask
from pydantic import BaseModel, Field, ConfigDict, field_validator
from .science import write_json, pdb_lines
from .engines import capabilities
from .protocol import resolve as resolve_protocol

BASE=Path(__file__).resolve().parents[1]
DATA=Path(os.environ.get("DOCKSTUDIO_DATA",str(Path.home()/ "DockStudioProjects"))).expanduser().resolve()
DATA.mkdir(parents=True,exist_ok=True)
MAX_FILE=30*1024*1024
app=FastAPI(title="R7S DockStudio",version="0.3.1-alpha")
processes={}; lock=threading.Lock()

class Settings(BaseModel):
    model_config=ConfigDict(extra="forbid")
    name:str=Field(min_length=1,max_length=100)
    mode:str="custom"
    seed_count:int=Field(default=1,ge=1,le=5)
    preserve_geometry:bool=True
    protein_only:bool=True
    auto_hetero:bool=True
    engine:str="vina"
    strategy:str="auto"
    chain:str=Field(default="",max_length=1)
    remove_het:str=Field(default="",max_length=120)
    pdb_confirm:bool=False
    pdb_charge:int=Field(default=0,ge=-5,le=5)
    bond_smiles:str=Field(default="",max_length=1000)
    conformers:int=Field(default=1,ge=1,le=10)
    pockets:int=Field(default=5,ge=1,le=12)
    poses:int=Field(default=10,ge=1,le=20)
    cpu:int=Field(default=2,ge=1,le=max(1,min(64,os.cpu_count() or 1)))
    exhaustiveness:int=Field(default=8,ge=1,le=128)
    ad4_runs:int=Field(default=10,ge=1,le=100)
    ad4_evals:int=Field(default=2500000,ge=1000,le=10000000)
    seed:int=Field(default=42,ge=1,le=2147483000)
    refine:bool=True
    ad4_complete_output:bool=True
    native_smiles:str=Field(default="",max_length=1000)
    reference_confirmed:bool=False
    plip_analysis:bool=False
    center:list[float]=Field(default=[0.,0.,0.],min_length=3,max_length=3)
    size:list[float]=Field(default=[22.,22.,22.],min_length=3,max_length=3)
    @field_validator("mode")
    @classmethod
    def check_mode(cls,v):
        if v not in {"quick","standard","advanced","research","custom"}: raise ValueError("Invalid docking mode")
        return v
    @field_validator("engine")
    @classmethod
    def check_engine(cls,v):
        if v not in {"vina","ad4","both"}: raise ValueError("Invalid engine")
        return v
    @field_validator("strategy")
    @classmethod
    def check_strategy(cls,v):
        if v not in {"auto","native","geometric","manual"}: raise ValueError("Invalid strategy")
        return v
    @field_validator("size")
    @classmethod
    def check_size(cls,v):
        if not all(8<=x<=44 for x in v): raise ValueError("Grid dimensions must be 8–44 Å")
        return v
    @field_validator("center")
    @classmethod
    def check_center(cls,v):
        if not all(-10000<=x<=10000 for x in v): raise ValueError("Invalid centre")
        return v

@app.middleware("http")
async def local_only(request:Request,call_next):
    host=request.headers.get("host","").split(":")[0]
    if host not in ("127.0.0.1","localhost","testserver"):
        return JSONResponse({"detail":"Loopback access only"},status_code=403)
    origin=request.headers.get("origin")
    if origin and origin not in (f"http://{request.headers.get('host')}",f"https://{request.headers.get('host')}"):
        return JSONResponse({"detail":"Cross-origin access not allowed"},status_code=403)
    return await call_next(request)

def project(pid):
    if not re.fullmatch(r"[0-9a-f]{32}",pid): raise HTTPException(404,"Unknown project")
    p=DATA/pid
    if p.is_symlink() or not p.resolve().is_relative_to(DATA.resolve()): raise HTTPException(404,"Unknown project")
    if not (p/"settings.json").is_file(): raise HTTPException(404,"Unknown project")
    return p

def read_state(p):
    try: s=json.loads((p/"status.json").read_text())
    except (OSError,ValueError): s={"status":"queued","stage":"Queued","progress":0,"messages":[]}
    worker=processes.get(p.name)
    if s["status"] in ("running","queued") and (worker is None or worker.poll() is not None):
        s.update(status="interrupted",stage="Interrupted",messages=s.get("messages",[])+["Worker not running. Partial files preserved; start a new project to rerun."])
    return s

@app.get("/api/system")
def system():
    d=shutil.disk_usage(DATA)
    return {"version":"0.3.1-alpha","dependencies":capabilities(),"cpu":os.cpu_count(),"data_dir":str(DATA),"free_bytes":d.free}
@app.get("/api/projects")
def projects():
    out=[]
    for p in DATA.iterdir():
        try:
            s=json.loads((p/"settings.json").read_text())
            out.append({"id":p.name,"name":s["name"],"engine":s["engine"],**read_state(p),"created":p.stat().st_mtime})
        except (OSError,ValueError,KeyError): continue
    return sorted(out,key=lambda x:x["created"],reverse=True)
async def save_upload(upload,path):
    size=0
    with path.open("wb") as f:
        while chunk:=await upload.read(1024*1024):
            size+=len(chunk)
            if size>MAX_FILE: raise HTTPException(413,"Each structure is limited to 30 MB")
            f.write(chunk)
    if not size: raise HTTPException(400,"Empty structure file")

@app.post("/api/ligand/inspect")
async def inspect_ligand(ligand:UploadFile=File(...),bond_smiles:str=Form(""),pdb_charge:int=Form(0)):
    """Dry-run PDB chemistry on a disposable local temporary file."""
    if Path(ligand.filename or "").suffix.lower()!=".pdb": raise HTTPException(400,"Select a ligand .pdb file.")
    if len(bond_smiles)>1000 or not -5<=pdb_charge<=5: raise HTTPException(400,"Invalid template or charge.")
    from .pdb_ligand import load
    with tempfile.TemporaryDirectory(prefix="dockstudio-ligand-") as temp:
        f=Path(temp)/"ligand.pdb";await save_upload(ligand,f)
        try: _,report=await asyncio.to_thread(load,f,bond_smiles,pdb_charge,False,True)
        except Exception as e: raise HTTPException(400,str(e))
        return report

@app.post("/api/projects")
async def create(settings:str=Form(...),protein:UploadFile=File(...),ligand:UploadFile|None=File(None),chemistry:str=Form(""),reference:UploadFile|None=File(None)):
    try: s=resolve_protocol(Settings.model_validate_json(settings).model_dump())
    except Exception as e: raise HTTPException(400,str(e))
    ext=Path(protein.filename or "").suffix.lower()
    if ext not in (".pdb",".pdbqt",".cif",".mmcif"): raise HTTPException(400,"Unsupported protein extension")
    if not ligand and not chemistry.strip(): raise HTTPException(400,"Supply ligand file or molecular string")
    if ligand:
        lext=Path(ligand.filename or "").suffix.lower()
        if lext not in (".pdb",".pdbqt",".sdf",".mol",".mol2",".smi",".smiles",".inchi"): raise HTTPException(400,"Unsupported ligand extension")
        if lext==".pdb" and not (s["pdb_confirm"] or s["bond_smiles"].strip()): raise HTTPException(400,"For ligand PDB use the visible chemistry panel: supply authoritative SMILES, or inspect the inferred all-atom chemistry and confirm it.")
    else:
        if len(chemistry)>2000: raise HTTPException(400,"Molecular string too long")
        lext=".inchi" if chemistry.startswith("InChI=") else ".smi"
    if reference or s["native_smiles"]:
        if not s["reference_confirmed"]: raise HTTPException(400,"Confirm that the native reference is chemically reviewed and in the original receptor coordinate frame.")
        if reference and Path(reference.filename or "").suffix.lower() not in (".sdf",".mol",".pdbqt"): raise HTTPException(400,"Reference must be SDF, MOL or PDBQT with original 3D coordinates.")
        if reference and s["native_smiles"]: raise HTTPException(400,"Choose either a reference file or extracted-native SMILES, not both.")
    deps=capabilities()
    if s["engine"] in ("vina","both") and not deps["vina"]: raise HTTPException(409,"Vina is not installed")
    if s["engine"] in ("ad4","both") and not (deps["autodock4"] and deps["autogrid4"]): raise HTTPException(409,"Install AutoDock4 AND AutoGrid4 first")
    # Single active job per local instance. Reserve slot before async file I/O.
    with lock:
        if any(p is None or p.poll() is None for p in processes.values()): raise HTTPException(409,"A docking job is already active")
        pid=uuid.uuid4().hex; processes[pid]=None
    p=DATA/pid
    try:
        (p/"inputs").mkdir(parents=True)
        await save_upload(protein,p/"inputs"/("protein"+ext))
        if ligand:
            ligand_path=p/"inputs"/("ligand"+lext)
            await save_upload(ligand,ligand_path)
            if lext==".pdb":
                from .pdb_ligand import load
                try: await asyncio.to_thread(load,ligand_path,s["bond_smiles"],s["pdb_charge"],s["pdb_confirm"])
                except Exception as e: raise HTTPException(400,str(e))
        else: (p/"inputs"/("ligand"+lext)).write_text(chemistry.strip()+"\n")
        if reference: await save_upload(reference,p/"inputs"/("reference"+Path(reference.filename).suffix.lower()))
        write_json(p/"settings.json",s)
        write_json(p/"status.json",{"status":"queued","stage":"Queued","progress":0,"messages":[]})
        with (p/"worker.log").open("w") as f:
            worker=subprocess.Popen([sys.executable,"-m","dockstudio.worker",str(p)],cwd=BASE,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
        with lock: processes[pid]=worker
        return {"id":pid}
    except Exception:
        processes.pop(pid,None); shutil.rmtree(p,ignore_errors=True); raise

@app.get("/api/projects/{pid}")
def detail(pid:str):
    p=project(pid)
    s=json.loads((p/"settings.json").read_text())
    state=read_state(p)
    summary=p/"results"/"summary.json"
    files=[{"path":str(f.relative_to(p)),"bytes":f.stat().st_size} for f in sorted(p.rglob("*")) if f.is_file() and not f.name.endswith(".tmp")]
    return {"id":pid,"settings":s,"state":state,"files":files,"results":json.loads(summary.read_text()) if summary.is_file() else None}

def trash_root():
    t=DATA/".trash"
    if t.is_symlink(): raise HTTPException(409,"Trash directory must not be a symbolic link")
    t.mkdir(exist_ok=True)
    return t

def trashed(pid):
    if not re.fullmatch(r"[0-9a-f]{32}",pid): raise HTTPException(404,"Unknown project")
    t=trash_root(); p=t/pid
    if p.is_symlink() or not p.resolve().is_relative_to(t.resolve()) or not (p/"settings.json").is_file():
        raise HTTPException(404,"Unknown trashed project")
    return p

@app.delete("/api/projects/{pid}")
def delete_project(pid:str):
    # A reversible, local-only move; permanent deletion requires a second explicit action.
    with lock:
        p=project(pid)
        proc=processes.get(pid)
        if pid in processes and (proc is None or proc.poll() is None):
            raise HTTPException(409,"Cancel or finish the active job first.")
        raw=json.loads((p/"status.json").read_text())
        if raw.get("status") in ("queued","running") and proc is None:
            raise HTTPException(409,"Worker status is uncertain after a restart; confirm it has stopped before deleting.")
        destination=trash_root()/pid
        if destination.exists(): raise HTTPException(409,"Project already in trash")
        p.rename(destination)
        processes.pop(pid,None)
    return {"id":pid,"status":"trashed"}

@app.get("/api/trash")
def list_trash():
    rows=[]
    for p in trash_root().iterdir():
        if p.is_symlink() or not re.fullmatch(r"[0-9a-f]{32}",p.name): continue
        try:
            settings=json.loads((p/"settings.json").read_text())
            rows.append({"id":p.name,"name":settings["name"],"engine":settings.get("engine",""),"created":p.stat().st_mtime})
        except (OSError,ValueError,KeyError): continue
    return sorted(rows,key=lambda r:r["created"],reverse=True)

@app.post("/api/trash/{pid}/restore")
def restore_project(pid:str):
    with lock:
        p=trashed(pid); destination=DATA/pid
        if destination.exists(): raise HTTPException(409,"Project ID already exists")
        p.rename(destination)
    return {"id":pid,"status":"restored"}

@app.delete("/api/trash/{pid}")
def purge_project(pid:str):
    with lock:
        p=trashed(pid)
        shutil.rmtree(p)
    return {"id":pid,"status":"deleted"}

@app.post("/api/projects/{pid}/cancel")
def cancel(pid:str):
    p=project(pid); proc=processes.get(pid)
    if not proc or proc.poll() is not None: raise HTTPException(409,"No active job")
    if os.name=="posix": os.killpg(proc.pid,signal.SIGTERM)
    else: proc.terminate()
    proc.wait(timeout=10)
    s=read_state(p); s.update(status="cancelled",stage="Cancelled"); write_json(p/"status.json",s)
    return s

@app.get("/api/projects/{pid}/files/{name:path}")
def download(pid:str,name:str):
    p=project(pid); f=(p/name).resolve()
    if not f.is_relative_to(p) or not f.is_file() or f.name.endswith(".tmp"): raise HTTPException(404,"File not found")
    return FileResponse(f,filename=f.name)

@app.get("/api/projects/{pid}/structure")
def structure(pid:str,pose:str):
    p=project(pid); f=(p/pose).resolve(); rec=p/"prepared"/"receptor.pdbqt"
    if not f.is_relative_to(p) or not f.is_file() or not f.name.startswith("pose_") or f.suffix!=".pdbqt" or not rec.is_file(): raise HTTPException(404,"Pose unavailable")
    from .science import atoms, nearby_residues
    from .interactions import calculate
    bonds=[]
    try:
        from meeko import PDBQTMolecule, RDKitMolCreate
        m=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(f.read_text(),skip_typing=True))[0]
        if m:
            c=m.GetConformer()
            for b in m.GetBonds():
                i,j=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
                if m.GetAtomWithIdx(i).GetAtomicNum()>1 and m.GetAtomWithIdx(j).GetAtomicNum()>1:
                    bonds.append([list(c.GetAtomPosition(i)),list(c.GetAtomPosition(j))])
    except Exception:
        pass
    from .viewer import secondary_structure
    input_path=next((p/"inputs").glob("protein.*"),None)
    receptor,ligand=atoms(rec),atoms(f)
    native=[]
    for path in sorted((p/"prepared").glob("native_*.pdb")):
        try:
            native.extend(atoms(path))
        except ValueError:
            continue
    heavy=[a["xyz"] for a in ligand if a["element"].upper() not in {"H","HD","HS"}]
    return {"receptor":receptor,"ligand":ligand,"ligand_bonds":bonds,
            "native_ligand":native,
            "pose_contacts":nearby_residues(rec,heavy or [a["xyz"] for a in ligand],cutoff=4.5),
            "hydrogen_bonds":calculate(receptor,ligand),
            "secondary_structure":secondary_structure(input_path) if input_path else []}

def native_attempt(pid,pose=None):
    p=project(pid)
    state=read_state(p)
    if state["status"] in ("queued","running"): raise HTTPException(409,"Wait for docking completion.")
    try:
        summary=json.loads((p/"results"/"summary.json").read_text())["engines"]["ad4"]
        choices=[summary["best"],*summary["poses"]]
        selected=next((x for x in choices if x["file"]==pose),None) if pose else summary["best"]
        if not selected: raise ValueError("Unknown ranked pose")
        f=(p/selected["file"]).resolve()
        d=f.parent
        if not f.is_file() or not d.is_relative_to(p/"ad4") or not (d/"ligand.dlg").is_file(): raise ValueError("Native DLG unavailable")
        return p,d,selected
    except (OSError,ValueError,KeyError,TypeError) as e: raise HTTPException(404,str(e))

@app.get("/api/projects/{pid}/native-ad4")
def native_ad4(pid:str,pose:str|None=None):
    from .native_output import audit
    p,d,selected=native_attempt(pid,pose)
    data=audit(d)
    return {**data,"attempt":str(d.relative_to(p)),"selected_pose":selected,"is_best":pose is None or selected.get("rank")==1}

@app.get("/api/projects/{pid}/native-ad4/archive")
def native_ad4_archive(pid:str,pose:str|None=None):
    from .native_output import audit
    p,d,selected=native_attempt(pid,pose)
    data=audit(d,hashes=True)
    fd,name=tempfile.mkstemp(suffix=".zip");os.close(fd);tmp=Path(name)
    try:
        with zipfile.ZipFile(tmp,"w",zipfile.ZIP_DEFLATED,allowZip64=True) as z:
            # Include every file of this exact attempt, not a combination of pockets.
            for f in sorted(d.iterdir()):
                if f.is_file() and f.resolve().is_relative_to(d) and not f.name.endswith(".tmp") and f.name!="native_output_audit.json": z.write(f,f.name)
            z.writestr("native_output_audit.json",json.dumps({**data,"attempt":str(d.relative_to(p)),"selected_pose":selected},indent=2,allow_nan=False))
        return FileResponse(tmp,media_type="application/zip",filename=f"DockStudio-{pid[:8]}-AD4-{d.name}.zip",background=BackgroundTask(tmp.unlink,missing_ok=True))
    except BaseException:
        tmp.unlink(missing_ok=True);raise

@app.get("/api/projects/{pid}/archive")
def archive(pid:str,group:str="all"):
    p=project(pid); state=read_state(p)
    if state["status"] in ("queued","running"): raise HTTPException(409,"Wait for job completion before exporting archive")
    if group not in ("all","vina","ad4","results","prepared","validation"): raise HTTPException(400,"Unknown archive selection")
    selected=p if group=="all" else p/group
    if not selected.is_dir(): raise HTTPException(404,"No such output group")
    fd, temp_name = tempfile.mkstemp(suffix=".zip"); os.close(fd); temp=Path(temp_name)
    with zipfile.ZipFile(temp,"w",zipfile.ZIP_DEFLATED,allowZip64=True) as z:
        for f in sorted(selected.rglob("*")):
            if f.is_file() and not f.name.endswith(".tmp") and f.resolve().is_relative_to(p): z.write(f,str(f.relative_to(p)))
    return FileResponse(temp,media_type="application/zip",filename=f"DockStudio-{pid[:8]}-{group}.zip",background=BackgroundTask(temp.unlink,missing_ok=True))

app.mount("/",StaticFiles(directory=BASE/"static",html=True),name="static")
if __name__=="__main__":
    import uvicorn
    uvicorn.run(app,host="127.0.0.1",port=8765)
