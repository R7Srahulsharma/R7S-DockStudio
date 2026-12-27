"""Runs the official Vina Python engine in an isolated process."""
from vina import Vina
from pathlib import Path
from importlib.metadata import version
c=dict(line.strip().split(" = ",1) for line in Path("config.txt").read_text().splitlines())
print("AutoDock Vina Python",version("vina"),flush=True)
v=Vina(sf_name="vina",cpu=int(c["cpu"]),seed=int(c["seed"]))
v.set_receptor("receptor.pdbqt")
v.set_ligand_from_file("ligand.pdbqt")
v.compute_vina_maps(center=[float(c["center_"+a]) for a in "xyz"],box_size=[float(c["size_"+a]) for a in "xyz"])
v.dock(exhaustiveness=int(c["exhaustiveness"]),n_poses=int(c["num_modes"]))
v.write_poses("vina_out.pdbqt",n_poses=int(c["num_modes"]),energy_range=float(c["energy_range"]),overwrite=True)
print(v.energies(n_poses=int(c["num_modes"])),flush=True)
