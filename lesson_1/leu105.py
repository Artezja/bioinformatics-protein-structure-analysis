from pathlib import Path 
from Bio.PDB.MMCIFParser import MMCIFParser 
from Bio.PDB.Polypeptide import is_aa
from math import sqrt


project_root = Path(__file__).resolve().parent.parent
cif_file = project_root / "data" / "2HHB.cif"

parser = MMCIFParser(QUIET=True)
structure = parser.get_structure("2HHB", str(cif_file))

print("Struktura została wczytana.")

model = structure[0]

atoms_x = []
atoms_y = []
atoms_z = []
for chain in model:
    for residue in chain:
        if is_aa(residue, standard=True):
            for atom in residue:
                x, y, z = atom.get_coord() 
                #pobiera współrzędne atomu w przestrzeni 3D (x, y, z)
                atoms_x.append(x) #dodaje współrzędną x do listy współrzędnych x
                atoms_y.append(y) #dodaje współrzędną y do listy współrzędnych y
                atoms_z.append(z) #dodaje współrzędną z do listy współrz

# Środek geometrczyny atomów (średnia współrzędnych x, y, z)
ave_x = sum(atoms_x)/len(atoms_x)
ave_y = sum(atoms_y)/len(atoms_y)
ave_z = sum(atoms_z)/len(atoms_z)

print(f"Środek geometrczyny atomów: ({ave_x:.2f}, {ave_y:.2f}, {ave_z:.2f})")


# Obliczanie odległości atomów od środka geometrczyny
d_list = []
for (x,y,z) in zip(atoms_x, atoms_y, atoms_z):
    d = sqrt((x-ave_x)**2+(y-ave_y)**2+(z-ave_z)**2)
    d_list.append(d)

radius = max(d_list) #Promień/Największa odległość atomu od środka geometrczynego

print(f"Odległość atomu od środka geometrycznego: {radius} Å")

leuatom_x = []
leuatom_y = []
leuatom_z = []

for chain in model:
    if chain.id == "D":
        for residue in chain:
            if is_aa(residue, standard=True):
                #print(residue.get_resname()) #wypisanie aminokwasów
                if residue.get_resname() == "LEU"  and residue.id[1] == 105:
                    for atom in residue:
                        x, y, z = atom.get_coord()
                        leuatom_x.append(x)
                        leuatom_y.append(y)
                        leuatom_z.append(z)

ave_leu_x = sum(leuatom_x)/len(leuatom_x)
ave_leu_y = sum(leuatom_y)/len(leuatom_y)
ave_leu_z = sum(leuatom_z)/len(leuatom_z)

print(f"Środek geometryczny atomów LEU105: ({ave_leu_x}, {ave_leu_y}, {ave_leu_z})")

distance_leu105_center = sqrt((ave_leu_x-ave_x)**2+(ave_leu_y-ave_y)**2+(ave_leu_z-ave_z)**2)
print(f"Odległość środka geometrycznego atomów LEU105 od środka geometrycznego atomów białka: {distance_leu105_center:.2f} Å")

percentage_distance = (distance_leu105_center/radius)*100
print(f"Odległość środka geometrycznego atomów LEU105 od środka geometrycznego atomów białka w procentach: {percentage_distance:.2f}%")

