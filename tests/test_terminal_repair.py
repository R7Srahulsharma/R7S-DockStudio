import json, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
from dockstudio.terminal_repair import select_candidate, validate, merge_modeled_oxygen, planar_oxygen_model
from dockstudio.prepare import prepare_receptor

def atom(serial, name, res, seq, x, chain="A", record="ATOM  ", y=0.0):
    return f"{record}{serial:5d} {name:>4} {res:>3} {chain}{seq:4d}    {x:8.3f}{y:8.3f}{0:8.3f}  1.00 20.00          {name[0]:>2}"

def oxt():
    return atom(7,"OXT","ALA",10,3.2,y=-1.1)

def qttext(records):
    return "\n".join(l[:66]+("    -0.550 OA" if l[76:78].strip()=="O" else "     0.000 "+l[76:78].strip()) for l in records)+"\n"

def mock_oxygen(cmd,cwd):
    assert cmd[2]=="--complete-oxygen"
    lines=(cwd/cmd[3]).read_text().splitlines()
    modeled=[l for l in lines if l.startswith("ATOM  ")]+[oxt()]
    output,report=merge_modeled_oxygen(lines,modeled,["A","10","","ALA"])
    (cwd/cmd[4]).write_text("\n".join(output)+"\n")
    report["status"]="reconstructed"
    (cwd/cmd[5]).write_text(json.dumps(report))

def fixture():
    return [atom(1,"N","ALA",10,0),atom(2,"CA","ALA",10,1.4),
            atom(3,"C","ALA",10,2.5),atom(4,"O","ALA",10,3.2,y=1.0),
            atom(5,"CB","ALA",10,1.8),atom(6,"N","PRO",11,3.83)]
MSG = "Template matching failed for: ['A:11'] heavy_miss=6"

class Regression(unittest.TestCase):
    def test_candidate(self):
        a=fixture(); r,p=select_candidate(a,a,MSG)
        self.assertEqual(r,a[:-1]); self.assertEqual(p["removed_residue"],["A","11","","PRO"])
    def test_not_matching_meeko(self):
        a=fixture(); self.assertIsNone(select_candidate(a,a,"Template matching failed A:110"))
    def test_intact_terminal(self):
        a=fixture()+[atom(7,"CA","PRO",11,4.0)]
        self.assertIsNone(select_candidate(a,a,MSG))
    def test_internal_backbone(self):
        a=fixture()+[atom(7,"N","ALA",12,6)]
        self.assertIsNone(select_candidate(a,a,MSG))
    def test_other_missing_backbone(self):
        a=fixture(); del a[1]; self.assertIsNone(select_candidate(a,a,MSG))
    def test_distance(self):
        a=fixture(); a[-1]=atom(6,"N","PRO",11,8); self.assertIsNone(select_candidate(a,a,MSG))
    def test_chain(self):
        a=fixture()+[atom(7,"N","ALA",20,9,chain="B")]
        self.assertIsNone(select_candidate(a,a,MSG))
    def test_cofactor(self):
        a=fixture()+[atom(7,"ZN","ZN",30,9,record="HETATM")]
        self.assertIsNone(select_candidate(a,a,MSG))
    def test_chain_break(self):
        a=fixture(); self.assertIsNone(select_candidate(a[:-1]+["TER",a[-1]],a,MSG))
    def test_explicit_bond(self):
        a=fixture(); self.assertIsNone(select_candidate(a+["CONECT    6    3"],a,MSG))
    def test_duplicate(self):
        a=fixture(); self.assertIsNone(select_candidate(a+[a[-1]],a+[a[-1]],MSG))
    def test_quality(self):
        a=fixture()
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); before=d/"before.pdb"; repaired=d/"repaired.pdb"; hydro=d/"hydro.pdb"; qt=d/"receptor.pdbqt"
            for p in (before,repaired):p.write_text("\n".join(a[:-1])+"\n")
            result=a[:-1]+[oxt()]
            repaired.write_text("\n".join(result)+"\n")
            hydro.write_text("\n".join(result)+"\n")
            qt.write_text(qttext(result))
            self.assertAlmostEqual(validate(before,repaired,hydro,qt,["A","10","","ALA"])["meeko_pdbqt"]["terminal_C_OXT_distance_A"],(0.7**2+1.1**2)**.5)
            hydro.write_text("\n".join(a[:-1])+"\n")
            with self.assertRaises(ValueError):validate(before,repaired,hydro,qt,["A","10","","ALA"])
    def test_moved_atoms(self):
        a=fixture()
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); before=d/"before.pdb"; repaired=d/"repaired.pdb"
            before.write_text("\n".join(a[:-1])+"\n")
            repaired.write_text("\n".join([atom(1,"N","ALA",10,.1)]+a[1:-1])+"\n")
            with self.assertRaisesRegex(ValueError,"coordinate change"):
                validate(before,repaired,repaired,repaired,["A","10","","ALA"])
    def test_prepare_integration_direct_trim(self):
        a=fixture()
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); source=d/"source.pdb"; source.write_text("\n".join(a)+"\nEND\n")
            dest=d/"prepared"
            def run(cmd,cwd,log):
                if "--complete-oxygen" in cmd:
                    mock_oxygen(cmd,cwd)
                    return
                src=cmd[cmd.index("--read_pdb")+1]
                if src=="receptor_cleaned.pdb":
                    (cwd/log).write_text(MSG); raise RuntimeError("synthetic failure")
                if src=="receptor_terminal_trimmed.pdb":
                    (cwd/log).write_text("Synthetic diagnostic success")
                    return
                self.assertEqual(src,"receptor_terminal_completed.pdb")
                result=a[:-1]+[oxt()]
                (cwd/"receptor_hydrogenated.pdb").write_text("\n".join(result)+"\n")
                (cwd/"receptor.pdbqt").write_text(qttext(result))
            with patch("dockstudio.prepare.shutil.which",return_value="/mock/meeko"):
                self.assertTrue(prepare_receptor(source,dest,{},run).is_file())
            report=json.loads((dest/"terminal_repair_report.json").read_text())
            self.assertEqual(report["status"],"passed_coordinate_and_terminal_checks")
            self.assertNotIn(a[-1],(dest/"receptor_cleaned.pdb").read_text())
            self.assertIn(a[-1],(dest/"receptor_before_repair.pdb").read_text())
    def test_prepare_integration_sidechain_fallback(self):
        a=fixture(); a.pop(4) # missing CB in retained ALA
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); source=d/"source.pdb"; source.write_text("\n".join(a)+"\nEND\n")
            dest=d/"prepared"
            def run(cmd,cwd,log):
                if "--complete-oxygen" in cmd:
                    mock_oxygen(cmd,cwd)
                    return
                if "--read_pdb" not in cmd:
                    self.assertEqual(cmd[2],"receptor_terminal_trimmed.pdb")
                    (cwd/"receptor_repaired.pdb").write_text("\n".join(a[:-1]+[atom(5,"CB","ALA",10,1.8)])+"\nEND\n")
                    (cwd/"receptor_repair.json").write_text('{"status":"repaired","added_atom_count":1}')
                    return
                src=cmd[cmd.index("--read_pdb")+1]
                if src!="receptor_terminal_completed.pdb":
                    (cwd/log).write_text(MSG if src=="receptor_cleaned.pdb" else "Template matching failed A:10 heavy_miss=1")
                    raise RuntimeError("synthetic failure")
                result=a[:-1]+[atom(5,"CB","ALA",10,1.8),oxt()]
                (cwd/"receptor_hydrogenated.pdb").write_text("\n".join(result)+"\n")
                (cwd/"receptor.pdbqt").write_text(qttext(result))
            with patch("dockstudio.prepare.shutil.which",return_value="/mock/meeko"):
                prepare_receptor(source,dest,{},run)
            report=json.loads((dest/"protein_preparation.json").read_text())
            self.assertEqual(report["terminal_repair"]["status"],"passed_coordinate_and_terminal_checks")
            self.assertEqual(report["structural_repair"]["added_atom_count"],1)

    def test_oxygen_merge_preserves_original_records(self):
        a=fixture()[:-1]
        output,r=merge_modeled_oxygen(a+["TER","END"],a+[oxt()],["A","10","","ALA"])
        self.assertEqual(output[:len(a)],a)
        self.assertEqual(output[-2:],["TER","END"])
        self.assertEqual(r["added_atom"],"OXT")
        self.assertEqual(len(output),len(a)+3)
    def test_oxygen_merge_rejects_clash(self):
        a=fixture()[:-1]
        bad=atom(7,"OXT","ALA",10,3.8)
        with self.assertRaisesRegex(ValueError,"contact"):
            merge_modeled_oxygen(a,a+[bad],["A","10","","ALA"])
    def test_oxygen_merge_rejects_moved_anchor(self):
        a=fixture()[:-1]
        b=a[:];b[2]=atom(3,"C","ALA",10,2.7)
        with self.assertRaisesRegex(ValueError,"anchor moved"):
            merge_modeled_oxygen(a,b+[oxt()],["A","10","","ALA"])
    def test_oxygen_parameter_check(self):
        a=fixture()[:-1]+[oxt()]
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); p=d/"protein.pdb"; q=d/"receptor.pdbqt"
            p.write_text("\n".join(a)+"\n")
            q.write_text(qttext(a).replace("-0.550 OA"," 0.550 OA"))
            with self.assertRaisesRegex(ValueError,"oxygen PDBQT type or charge"):
                validate(p,p,p,q,["A","10","","ALA"])

    def test_planar_oxygen_3ert_observed_anchors(self):
        coords={"N":(11.143,-10.851,3.258),"CA":(9.919,-10.056,3.339),
                "C":(8.658,-10.920,3.266),"O":(7.684,-10.473,2.622),"CB":(9.904,-9.013,2.221)}
        lines=[atom(i,name,"ALA",551,point[0],y=point[1])[:46]+f"{point[2]:8.3f}"+atom(i,name,"ALA",551,point[0],y=point[1])[54:] for i,(name,point) in enumerate(coords.items(),1)]
        modeled,geom=planar_oxygen_model(lines,["A","551","","ALA"])
        result,r=merge_modeled_oxygen(lines,modeled,["A","551","","ALA"])
        self.assertEqual(result[:-1],lines)
        self.assertAlmostEqual(r["C_OXT_distance_A"],1.25,places=3)
        self.assertTrue(119<geom["modeled_O_C_OXT_degrees"]<124)
        self.assertGreater(r["nearest_other_heavy_atom_distance_A"],2.0)
    def test_planar_oxygen_2vci_observed_anchors(self):
        coords={"N":(15.416,25.458,12.879),"CA":(15.640,26.804,13.377),"C":(14.536,27.703,12.895),
                "O":(14.093,27.432,11.777),"CB":(16.960,27.337,12.847)}
        lines=[atom(i,name,"GLU",223,point[0],y=point[1])[:46]+f"{point[2]:8.3f}"+atom(i,name,"GLU",223,point[0],y=point[1])[54:] for i,(name,point) in enumerate(coords.items(),1)]
        modeled,geom=planar_oxygen_model(lines,["A","223","","GLU"])
        result,r=merge_modeled_oxygen(lines,modeled,["A","223","","GLU"])
        self.assertEqual(result[:-1],lines)
        self.assertAlmostEqual(r["C_OXT_distance_A"],1.25,places=2)
        self.assertTrue(120<geom["modeled_O_C_OXT_degrees"]<125)
        self.assertGreater(r["nearest_other_heavy_atom_distance_A"],2.0)
    def test_planar_oxygen_invalid_anchor(self):
        with self.assertRaisesRegex(ValueError,"observed CA-C"):
            planar_oxygen_model(fixture()[:-1],["A","10","","ALA"])

    def test_terminal_oxygen_exchange_only(self):
        a=fixture()[:-1]+[oxt()]
        def swap(l):
            n=l[12:16].strip()
            if n=="O": return l[:12]+" OXT"+l[16:]
            if n=="OXT": return l[:12]+" O  "+l[16:]
            return l
        b=[swap(l) for l in a]
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); orig=d/"trimmed.pdb"; prep=d/"prep.pdb"; hydro=d/"hydro.pdb"; qt=d/"rec.pdbqt"
            orig.write_text("\n".join(a[:-1])+"\n")
            prep.write_text("\n".join(a)+"\n")
            hydro.write_text("\n".join(b)+"\n")
            qt.write_text(qttext(b))
            r=validate(orig,prep,hydro,qt,["A","10","","ALA"])
            for label in ("meeko_pdb","meeko_pdbqt"):
                self.assertEqual(r[label]["coordinate_mapping"],"terminal_O_OXT_name_exchange")
                self.assertEqual(r[label]["max_prepared_coordinate_change_A"],0)
            b[1]=atom(2,"CA","ALA",10,1.5)
            hydro.write_text("\n".join(b)+"\n")
            with self.assertRaisesRegex(ValueError,"coordinate change"):
                validate(orig,prep,hydro,qt,["A","10","","ALA"])
    def test_terminal_exchange_cannot_hide_missing_atoms(self):
        a=fixture()[:-1]+[oxt()]
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); prep=d/"prep.pdb"; hydro=d/"hydro.pdb"; qt=d/"rec.pdbqt"
            prep.write_text("\n".join(a)+"\n")
            hydro.write_text("\n".join(a[:-1])+"\n")
            qt.write_text(qttext(a))
            with self.assertRaisesRegex(ValueError,"identity set mismatch"):
                validate(prep,prep,hydro,qt,["A","10","","ALA"])

    def test_multiple_equivalent_oxygen_and_leucine_exchanges(self):
        a=[atom(20,"CD1","LEU",9,-3),atom(21,"CD2","LEU",9,-5)]+fixture()[:-1]+[oxt()]
        names={"CD1":" CD2","CD2":" CD1","O":" OXT","OXT":" O  "}
        b=[l[:12]+names[l[12:16].strip()]+l[16:] if l[12:16].strip() in names else l for l in a]
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); orig=d/"trimmed.pdb"; prep=d/"prep.pdb"; hydro=d/"hydro.pdb"; qt=d/"rec.pdbqt"
            orig.write_text("\n".join(a[:-1])+"\n"); prep.write_text("\n".join(a)+"\n")
            hydro.write_text("\n".join(b)+"\n"); qt.write_text(qttext(b))
            r=validate(orig,prep,hydro,qt,["A","10","","ALA"])
            for label in ("meeko_pdb","meeko_pdbqt"):
                self.assertEqual(len(r[label]["verified_name_exchanges"]),2)
                self.assertEqual(r[label]["max_prepared_coordinate_change_A"],0)
            # A residue other than LEU must not be accepted under the LEU rule.
            orig.write_text(orig.read_text().replace("LEU","ILE"))
            prep.write_text(prep.read_text().replace("LEU","ILE"))
            hydro.write_text(hydro.read_text().replace("LEU","ILE"))
            with self.assertRaisesRegex(ValueError,"coordinate change"):
                validate(orig,prep,hydro,qt,["A","10","","ALA"])
    def test_leucine_exchange_rejects_unequal_charges(self):
        a=[atom(20,"CD1","LEU",9,-3),atom(21,"CD2","LEU",9,-5)]+fixture()[:-1]+[oxt()]
        b=[a[0][:12]+" CD2"+a[0][16:],a[1][:12]+" CD1"+a[1][16:]]+a[2:]
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); prep=d/"prep.pdb"; h=d/"hydro.pdb"; q=d/"rec.pdbqt"
            prep.write_text("\n".join(a)+"\n"); h.write_text("\n".join(b)+"\n")
            lines=qttext(b).splitlines(); lines[0]=lines[0][:-7]+"0.100 C"
            q.write_text("\n".join(lines)+"\n")
            with self.assertRaisesRegex(ValueError,"inconsistent PDBQT parameters"):
                validate(prep,prep,h,q,["A","10","","ALA"])

if __name__ == "__main__":
    unittest.main(verbosity=2)
