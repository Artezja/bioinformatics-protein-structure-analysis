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

gluatom_x = []
gluatom_y = []
gluatom_z = []

for chain in model:
    if chain.id == "B":
        for residue in chain:
            if is_aa(residue, standard=True):
                #print(residue.get_resname()) #wypisanie aminokwasów
                if residue.get_resname() == "GLU"  and residue.id[1] == 6:
                    for atom in residue:
                        x, y, z = atom.get_coord()
                        gluatom_x.append(x)
                        gluatom_y.append(y)
                        gluatom_z.append(z)

ave_glu_x = sum(gluatom_x)/len(gluatom_x)
ave_glu_y = sum(gluatom_y)/len(gluatom_y)
ave_glu_z = sum(gluatom_z)/len(gluatom_z)

print(f"Środek geometryczny atomów GLU6: ({ave_glu_x}, {ave_glu_y}, {ave_glu_z})")

distance_glu6_center = sqrt((ave_glu_x-ave_x)**2+(ave_glu_y-ave_y)**2+(ave_glu_z-ave_z)**2)
print(f"Odległość środka geometrycznego atomów GLU6 od środka geometrycznego atomów białka: {distance_glu6_center:.2f} Å")

percentage_distance = (distance_glu6_center/radius)*100
print(f"Odległość środka geometrycznego atomów GLU6 od środka geometrycznego atomów białka w procentach: {percentage_distance:.2f}%")

