"""Conservative PDB ligand recovery: audited template or reviewed all-atom inference."""
from pathlib import Path
from collections import Counter
import math

MAX_PDB_LIGAND_ATOMS=400

def validate_block(block):
    records=[l for l in block.splitlines() if l.startswith(("ATOM  ","HETATM"))]
    if not records: raise ValueError("The ligand PDB contains no ATOM/HETATM records.")
    if len(records)>MAX_PDB_LIGAND_ATOMS: raise ValueError("PDB ligand exceeds 400 atoms; select one small molecule or supply a reviewed SDF/PDBQT.")
    if sum(l.startswith("MODEL") for l in block.splitlines())>1: raise ValueError("Multiple PDB models found; export exactly one ligand conformer.")
    if any(l[16:17].strip() for l in records): raise ValueError("Alternate ligand locations found; export one reviewed conformer.")
    serials=set()
    for l in records:
        try:
            serial=int(l[6:11]); xyz=[float(l[i:i+8]) for i in (30,38,46)]
        except (ValueError,IndexError): raise ValueError("Invalid PDB atom serial or fixed-column coordinates.")
        if serial in serials or not all(math.isfinite(x) for x in xyz): raise ValueError("Duplicate atom serial or invalid coordinate in ligand PDB.")
        serials.add(serial)
    return {"atoms_in_pdb":len(records),"conect_records":sum(l.startswith("CONECT") for l in block.splitlines())}

def load(path, template_smiles="", charge=0, confirmed=False, preview=False):
    """Prepare chemically reviewed heavy/full atom graph with original coordinates.

    Template route preserves PDB heavy coordinates and requires a complete molecular
    graph match. Untemplated route is allowed only for reviewed, explicitly
    hydrogenated 3D input with declared total formal charge.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdDetermineBonds, rdMolDescriptors
    p=Path(path)
    if p.stat().st_size>2*1024*1024: raise ValueError("PDB ligand exceeds the 2 MB inspection limit.")
    block=p.read_text(errors="replace"); info=validate_block(block)
    template_smiles=template_smiles.strip()
    if not template_smiles and not (confirmed or preview):
        raise ValueError("PDB ligand needs a reviewed bond-order template or explicit inference confirmation. Use the PDB ligand chemistry panel before starting.")
    def parse(proximity):
        m=Chem.MolFromPDBBlock(block,sanitize=False,removeHs=False,proximityBonding=proximity)
        if m is None or m.GetNumAtoms()!=info["atoms_in_pdb"]: raise ValueError("RDKit could not read every PDB atom; check atom names and element columns.")
        if m.GetNumConformers()!=1: raise ValueError("PDB ligand requires one coordinate conformer.")
        m.UpdatePropertyCache(strict=False)
        return m
    def inventory(m): return Counter(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum()!=1)
    warnings=[]
    if template_smiles:
        template=Chem.MolFromSmiles(template_smiles)
        if template is None: raise ValueError("Authoritative SMILES is invalid.")
        template=Chem.RemoveHs(template)
        if len(Chem.GetMolFrags(template))!=1: raise ValueError("Template must describe one connected chemical species, not a salt or mixture.")
        attempts=[]; mol=None
        # Prefer explicit CONECT; infer only connectivity when the template can verify every bond.
        for proximity in (False,True):
            try:
                raw=parse(proximity)
                if inventory(raw)!=inventory(template):
                    raise ValueError("PDB and template heavy-atom elements/count differ.")
                # Remove explicit hydrogen atoms without requiring tentative PDB bond orders to sanitize.
                rw=Chem.RWMol(raw)
                for atom_idx in reversed(range(raw.GetNumAtoms())):
                    if raw.GetAtomWithIdx(atom_idx).GetAtomicNum()==1: rw.RemoveAtom(atom_idx)
                heavy=rw.GetMol()
                heavy.UpdatePropertyCache(strict=False)
                if heavy.GetNumAtoms()!=template.GetNumAtoms() or heavy.GetNumBonds()!=template.GetNumBonds():
                    raise ValueError("PDB connectivity and template bond count differ.")
                candidate=AllChem.AssignBondOrdersFromTemplate(template,heavy)
                Chem.SanitizeMol(candidate)
                if Chem.MolToSmiles(candidate,isomericSmiles=False)!=Chem.MolToSmiles(template,isomericSmiles=False):
                    raise ValueError("Resolved chemical graph does not match the authoritative template.")
                if candidate.GetConformer().Is3D(): Chem.AssignStereochemistryFrom3D(candidate)
                Chem.AssignStereochemistry(candidate,cleanIt=True,force=True)
                if not candidate.HasSubstructMatch(template,useChirality=True):
                    raise ValueError("PDB coordinates do not reproduce the specified template stereochemistry.")
                mol=candidate
                info["method"]="SMILES template + "+("proximity connectivity" if proximity else "explicit CONECT connectivity")
                break
            except Exception as e: attempts.append(str(e)[:240])
        if mol is None: raise ValueError("Could not map the complete authoritative SMILES to the PDB. "+"; ".join(dict.fromkeys(attempts))+". Export a chemically reviewed SDF/MOL or PDBQT from the original molecule.")
        warnings.append("Bond orders/formal charge matched to the supplied template. Confirm its identity and protonation; original PDB heavy coordinates retained.")
    else:
        if not -5<=int(charge)<=5: raise ValueError("Declared total formal charge must be between -5 and +5.")
        mol=parse(False)
        if not mol.GetConformer().Is3D(): raise ValueError("Untemplated PDB needs explicit 3D coordinates; supply an authoritative SMILES or SDF.")
        if not any(a.GetAtomicNum()==1 for a in mol.GetAtoms()):
            raise ValueError("PDB has no explicit hydrogen atoms. Bond orders cannot safely be recovered from heavy-atom coordinates alone. Supply the molecule's authoritative SMILES or SDF/MOL/PDBQT.")
        if mol.GetNumAtoms()>150: raise ValueError("Coordinate-only bond-order inference is limited to 150 explicit atoms; supply an authoritative SMILES.")
        # RDKit determines connectivity and bond orders from the all-atom coordinates.
        try:
            rdDetermineBonds.DetermineBonds(mol,charge=int(charge),allowChargedFragments=True,embedChiral=True)
            Chem.SanitizeMol(mol)
            if sum(a.GetFormalCharge() for a in mol.GetAtoms())!=int(charge): raise ValueError("Recovered formal charge differs from declared charge.")
            if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()): raise ValueError("Unexpected radical electrons inferred.")
            if Chem.AddHs(mol).GetNumAtoms()!=mol.GetNumAtoms(): raise ValueError("Some implicit hydrogens remain; explicit H set may be incomplete.")
        except Exception as e: raise ValueError("All-atom PDB bond-order inference failed: "+str(e)[:260]+". Provide authoritative SMILES or use reviewed SDF/MOL/PDBQT.") from e
        info["method"]="RDKit all-atom coordinate bond-order inference"
        warnings.append("Inferred chemistry is not a measured or verified molecular identity. Review the recovered isomeric SMILES, charge and stereochemistry before docking.")
    if len(Chem.GetMolFrags(mol))!=1: raise ValueError("Recovered ligand contains disconnected fragments; supply one defined molecular species.")
    heavy=Chem.RemoveHs(mol)
    info.update({"smiles":Chem.MolToSmiles(heavy,isomericSmiles=True),"formal_charge":sum(a.GetFormalCharge() for a in mol.GetAtoms()),
                 "formula":rdMolDescriptors.CalcMolFormula(heavy),"heavy_atoms":heavy.GetNumAtoms(),
                 "warnings":warnings,"geometry_3d":mol.GetConformer().Is3D()})
    return mol,info
