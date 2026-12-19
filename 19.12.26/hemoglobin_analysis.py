from pathlib import Path #Praca ze ścieżkami w Pythonie
from Bio.PDB.MMCIFParser import MMCIFParser #odczytywanie struktur zapisanych w CIF
from Bio.PDB.Polypeptide import is_aa #rozpoznawanie reszt aminokwasowych
from Bio.SeqUtils import seq1 # zamiana kodu 3-literowego na 1-literowy


project_root = Path(__file__).resolve().parent.parent
cif_file = project_root / "data" / "2HHB.cif"
#.parent wskazuje folder
#.parent.parent przechodzi poziom wyżej, do głównego folderu projektu.
# wskazujemy folder data i plik CIF.

print("Ścieżka do pliku:", cif_file)
print("Czy plik istnieje?", cif_file.exists())

parser = MMCIFParser(QUIET=True) #parser - narzędzie do odczytu plików CIF
#QUIET=True - wycisza komunikaty ostrzegawcze parsera, nie wszytskie błędy

structure = parser.get_structure("2HHB", str(cif_file))
#2HHB - identyfikator struktury
#str(cif_file) - ścieżka do pliku jako tekst 
#structure - zmienna przechowująca odczytaną strukturę białka

print("Struktura została wczytana.")

model = structure[0] #wybiera pierwszy model struktury
print("Liczba modeli:", len(structure)) #ile modeli jest w strukturze

print("Łańcuchy białka:")
for chain in model:
    print("Łańcuch", chain.id)

print("\n Liczba reszt aminokwasowych:")
for chain in model:
    amino_acid_count = 0 #zmienna przechowująca liczbę reszt aminokwasowych w łańcuchu
    # za każdym razem zeruje licznik dla nowego łańcucha
    for residue in chain: #chain - aktualny łańcuch, residue - aktualna reszta aminokwasowa lub inny składnik struktury.
        if is_aa(residue, standard=True): #czy aktualna reszta jest jednym z 20 standardowych aminokwasów
            # is_aa - funkcja sprawdzająca, czy reszta jest aminokwasem
            amino_acid_count += 1

    print(f"Łańcuch {chain.id}: {amino_acid_count}")

print(seq1("VAL"))
print(seq1("GLU"))
print(seq1("ALA"))

# chain_A = model["A"] #model zawierał 4 łańuchy, wybieramy łańcuch A
# print("Analizowany łańcuch:", chain_A.id)

# ### --- Tworzymy sekwencję aminowkasową --- ###

# sequence = "" #zmienna przechowująca sekwencję aminokwasową łańcucha A
# for residue in chain_A:
#     if is_aa(residue, standard=True): #sprawdza, czy reszta jest aminokwasem
#         amino_acid = seq1(residue.get_resname())
#         #get_resname() - pobiera nazwę reszty aminokwasowej w formacie 3-literowym, np. VAL (walina)
#         #seq1("VAL") - zamienia nazwę 3-literową na 1-literową, np. V (walina)
#         sequence += amino_acid #dopisuje literę V do sekwencji aminokwasowej

# print("SEKWENCJA AMINOKWASOWA ŁAŃCUCHA A:")
# print(sequence)
# print("Długość sekwencji:", len(sequence))

print("\n--- Tworzymy sekwencję aminowkasową dla wszystkich łańcuchów ---\n")

for chain in model:
    sequence = ""
    for residue in chain:
        if is_aa(residue, standard=True):
            amino_acid = seq1(residue.get_resname())
            sequence += amino_acid
    print("\nŁańcuch:", chain.id)
    print("Sekwencja:", sequence)
    print("Długość", len(sequence))

