import sys
import os
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from coursera1.week1_code import read_file
import copy

codon_table = {}
with open('/Users/chankyle/Desktop/bioinformatics/coursera2/RNA_codon_table_1.txt', 'r') as f:
    for line in f.readlines():
        code = line.strip().split(" ")[0]
        if line.strip().split(" ")[1] == "-":
            codon_table[code] = ""
        else:
            codon_table[code] = line.strip().split(" ")[1]
        
def protein_translation(dna):
    result = ""
    codon = [dna[i:i+3] for i in range(0,len(dna),3)]
    for i in codon:
        if len(i) == 3:
            result+= codon_table[i]
    return result

def rc(dna):
    rc_map = {"A":"T","T":"A","G":"C","C":"G"}
    result = ""
    for i in dna:
        result+= rc_map[i]
    return result[::-1]
    

def find_substring(dna, peptide):
    result = []
    codon_len = 3*len(peptide)
    
    for i in range(len(dna)-codon_len+1):
        rna = dna[i:i+codon_len].replace("T","U")
        rc_rna = rc(dna[i:i+codon_len]).replace("T","U")

        if protein_translation(rna) == peptide or protein_translation(rc_rna) == peptide:
            result.append(rna.replace("U","T"))

    return result
        
        
Alphabet = ['G', 'A', 'S', 'P', 'V', 'T', 'C', 'I', 'L', 'N', 'D', 'K', 'Q', 'E', 'M', 'H', 'F', 'R', 'Y', 'W'] 

aminoAcidMass = {
    'G': 57,
    'A': 71,
    'S': 87,
    'P': 97,
    'V': 99,
    'T': 101,
    'C': 103,
    'I': 113, 
    'L': 113,
    'N': 114,
    'D': 115,
    'K': 128,
    'Q': 128,
    'E': 129, 
    'M': 131, 
    'H': 137, 
    'F': 147, 
    'R': 156, 
    'Y': 163,
    'W': 186
}

def linear_spectum(peptide, alphabet, aa_mass):
    prefix_mass = [0]
    for i in range(len(peptide)):
        for a in alphabet:
            if a == peptide[i]:
                prefix_mass.append(prefix_mass[-1] + aminoAcidMass[a])
    l_spectum = [0]
    for i in range(len(peptide)):
        for j in range(i+1,len(peptide)+1):
            l_spectum.append(abs(prefix_mass[j]-prefix_mass[i]))
    return sorted(l_spectum)
def cyclic_spectum(peptide, alphabet, aa_mass):
    prefix_mass = [0]
    for i in range(len(peptide)):
        for a in alphabet:
            if a == peptide[i]:
                prefix_mass.append(prefix_mass[-1] + aminoAcidMass[a])
    peptide_mass = prefix_mass[-1]
    c_spectum = [0]
    for i in range(len(peptide)):
        for j in range(i+1,len(peptide)+1):
            c_spectum.append(abs(prefix_mass[j]-prefix_mass[i]))
            if i >0 and j < len(peptide):
                c_spectum.append(peptide_mass - (prefix_mass[j]-prefix_mass[i]))
    return sorted(c_spectum)

if __name__ == "__main__":
    peptide = 'NQTNELTNIEWDR'

    data = read_file('/Users/chankyle/Desktop/bioinformatics/coursera2/dataset/dataset_30248_2.txt')
    result = cyclic_spectum(peptide, Alphabet, aminoAcidMass)
    print(" ".join([str(i) for i in result]))
    
    # with open('/Users/chankyle/Desktop/bioinformatics/coursera2/answer/linearspectrum.txt','w') as f:
    #     output = [str(i) for i in result]
    #     f.write(" ".join(output))
    
