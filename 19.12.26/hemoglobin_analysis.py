from pathlib import Path #Praca ze ścieżkami w Pythonie
from Bio.PDB.MMCIFParser import MMCIFParser #odczytywanie struktur zapisanych w CIF
from Bio.PDB.Polypeptide import is_aa #rozpoznawanie reszt aminokwasowych
from Bio.SeqUtils import seq1 # zamiana kodu 3-literowego na 1-literowy
from Bio import Align
from Bio.Align import substitution_matrices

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

# print("\n--- Tworzymy sekwencję aminowkasową dla wszystkich łańcuchów ---\n")

# for chain in model:
#     sequence = ""
#     for residue in chain:
#         if is_aa(residue, standard=True):
#             amino_acid = seq1(residue.get_resname())
#             sequence += amino_acid
#     print("\nŁańcuch:", chain.id)
#     print("Sekwencja:", sequence)
#     print("Długość", len(sequence))

print("\n--- Analiza wsyztskich łańcuchów ---\n")

sequences = {} #słownik przechowujący sekwe=ncje aminokwasowe dla każdego łańcucha
for chain in model:
    sequence = ""
    for residue in chain:
        if is_aa(residue, standard=True):
            amino_acid = seq1(residue.get_resname())
            sequence += amino_acid
    sequences[chain.id] = sequence
    #dodaje sekwencję do słownika z kluczem będącym identyfikatorem łańcucha

    print("\nŁańcuch:", chain.id)
    print("Sekwencja:", sequence)
    print("Długość", len(sequence))

print("\nDostępne łańcuchy:")
print(sequences.keys()) 
#Wymienia wszystkie klucze w słowniku, czyli identyfikatory łańcuchów białka

### --- Sprawdzamy identyczność sekwencji w łańcuchach --- ###

print ("\nPorównanie sekwencji łańuchów")

print("A i C:", sequences["A"] == sequences["C"])
print("B i D:", sequences["B"] == sequences["D"])
print("A i B:", sequences["A"] == sequences["B"])

print("\n Porównanie A i B - różne sekwencje")

sequence_A = sequences["A"]
sequence_B = sequences["B"]

for index, (aa_A, aa_B) in enumerate(zip(sequence_A, sequence_B)):
    #aa_? - zmienne przechowujące aminokwasy z sekwencji A i B
    # zip() - łączy dwie sekwencje w pary aminokwasów z tych samych pozycji
    if aa_A != aa_B:
        #sprawdza czy aminokwasy są różne
        print("Pozycja:", index+1)
        print("Łańcuch A:", aa_A)
        print("Łańcuch B:", aa_B)

    
# ------

aligner = Align.PairwiseAligner()
# tworzymy obiekt(aligner), który będzie służył do porównywania sekwencji aminokwasowych
aligner.mode = "global"
# ustawiamy tryb globalnego dopasowania sekwencji
# co oznacza, że algorytm będzie próbował dopasować całe sekwencje do siebie, 
# a nie tylko ich fragmenty.

aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
# BLOSUM62 - macierz substytucji, która określa, jak podobne są różne aminokwasy do siebie.
aligner.open_gap_score = -10
#kara za rozpoczęcie luki w dopasowaniu sekwencji
aligner.extend_gap_score = -0.5
#kara za przedłużenie luki w dopasowaniu sekwencji

alignment = aligner.align(sequences["A"], sequences["B"])[0]
# aligner.align() - metoda, która wykonuje dopasowanie sekwencji A i B
print("\n--- GLOBAL ALIGNMENT: A vs B ---")
print(alignment)
print("Wynik wyrównania:", alignment.score)
# alignment.score - wynik dopasowania sekwencji, im wyższy wynik, tym lepsze dopasowanie.

