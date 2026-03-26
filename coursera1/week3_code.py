from week1_code import read_file, rc
from week2_code import neighbors, hamming_distance
import numpy as np
import pandas as pd
import math
import itertools
'''
MotifEnumeration(Dna, k, d)
    Patterns ← an empty set
    for each k-mer Pattern in Dna
        for each k-mer Pattern’ differing from Pattern by at most d mismatches
            if Pattern' appears in each string from Dna with at most d mismatches
                add Pattern' to Patterns
    remove duplicates from Patterns
    return Patterns
'''

def motif_enumeration(dna_list, k, d):

    patterns = []
    for dna in dna_list:
        for i in range(len(dna)-k+1):
            kmer = dna[i:i+k]
            for neighbor in neighbors(kmer,d):
                valid = True
                for dna2 in dna_list:
                    found = False
                    for j in range(len(dna2)-k+1):
                        kmer2 = dna2[j:j+k]
                        if hamming_distance(neighbor, kmer2) <= d:
                            found = True
                            break
                    if not found:
                        valid = False
                        break
                if valid:
                    # Here is to make sure the neighbor can be found in all the dna string
                    # If the neighbor cannot be found in one of the dna strin,
                    # found will be come False
                    # meaning the valid = False and break
                    patterns.append(neighbor)
                            
    return set(patterns)



def entropy(dna_list):

    l = len(dna_list[0])
    n = len(dna_list)

    freq = np.zeros((4,l))
    base_index = {"A":0,"C":1,"G":2,"T":3}

    for dna in dna_list:
        for i, base in enumerate(dna):
            freq[base_index[base], i] += 1

    probs = freq / n
    mask = probs > 0

    return -np.sum(probs[mask] * np.log2(probs[mask]))
    

'''
DistanceBetweenPatternAndStrings(Pattern, Dna)
    k ← |Pattern|
    distance ← 0
    for each string Text in Dna
        HammingDistance ← ∞
        for each k-mer Pattern’ in Text
            if HammingDistance > HammingDistance(Pattern, Pattern’)
                HammingDistance ← HammingDistance(Pattern, Pattern’)
        distance ← distance + HammingDistance
    return distance

Input: kmer and list of dna sequence with same length
Output: the total distance of the kmer with all the dna sequence
The lower the distance the better
'''

def distance_between_pattern_and_str(pattern, dna_list):
    k = len(pattern)
    d = 0
    for dna in dna_list:
        hamming_d = math.inf
        for i in range(len(dna)-k+1):
            if hamming_d > hamming_distance(pattern, dna[i:i+k]):
                hamming_d = hamming_distance(pattern, dna[i:i+k])
        d += hamming_d
    return d
'''
MedianString(Dna, k)
    distance ← ∞
    Patterns ← AllStrings(k)
    for i ← 0 to |Patterns|
        Pattern ← Patterns[i]
        if distance > DistanceBetweenPatternAndStrings(Pattern, Dna)
            distance ← DistanceBetweenPatternAndStrings(Pattern, Dna)
            Median ← Pattern
    return Median
'''
def median_string(dna_list, k):
    distance = math.inf
    # First i need to generate all the possible kmer
    all_kmer = itertools.product(['A','T','C','G'],repeat = k)
    
    for kmer in all_kmer:
        string = ''.join(kmer)
        if distance > distance_between_pattern_and_str(string, dna_list):
            distance = distance_between_pattern_and_str(string, dna_list)
            median_str = string
    
    return median_str




def most_probable_kmer(text, k, profile):
    """
    Return the profile-most probable k-mer in text.
    If there is a tie, return the first one.
    """
    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}

    best_kmer = text[:k]
    best_prob = -1

    for i in range(len(text) - k + 1):
        kmer = text[i:i+k]
        prob = 1.0

        for j, base in enumerate(kmer):
            prob *= profile[base_map[base], j]

        if prob > best_prob:
            best_prob = prob
            best_kmer = kmer

    return best_kmer

'''
GreedyMotifSearch(Dna, k, t)
    BestMotifs ← motif matrix formed by first k-mers in each string from Dna
    for each k-mer Motif in the first string from Dna
        Motif1 ← Motif
        for i = 2 to t
            form Profile from motifs Motif1, …, Motifi - 1
            Motifi ← Profile-most probable k-mer in the i-th string in Dna
        Motifs ← (Motif1, …, Motift)
        if Score(Motifs) < Score(BestMotifs)
            BestMotifs ← Motifs
    return BestMotifs


GreedyMotifSeach(dna, k)
    best_motifs <- arbitrarily set to the first kmer in each string in dna
    for each 'kmer' in the first string in dna
        potential_better_motifs <- one item list containing 'kmer'
        potential_better_motifs_profile <- generate_profile_matrix(potentially_better_motifs)
        for string in len(dna) #  except for the first string. This is where the original pseudocode uses the t parameter. 
            potential_better_motifs <- append the result of find_most_probable_kmer(dna[i], k, potentially_better_motifs_profile)
            potential_better_motifs_profile <- generate_profile_matrix(potential_better_motifs)
    if generate_score(potential_better_motifs) < generate_score(best_motifs)
         best_motifs <- potential_better_motifs
return best_motifs
'''
import numpy as np

def get_motif_profile(motifs, use_pseudocount=True):
    """
    Return a 4 x k profile matrix in row order:
    A, C, G, T
    """
    k = len(motifs[0])
    t = len(motifs)

    profile = {
        "A": [0] * k,
        "C": [0] * k,
        "G": [0] * k,
        "T": [0] * k
    }

    for motif in motifs:
        for i, base in enumerate(motif):
            profile[base][i] += 1

    profile_array = np.array([
        profile["A"],
        profile["C"],
        profile["G"],
        profile["T"]
    ], dtype=float)

    if use_pseudocount:
        profile_array = (profile_array + 1) / (t + 4)
    else:
        profile_array = profile_array / t

    return profile_array
def get_score(motifs):
    """
    Score = sum over columns of:
    number of motifs - max count in that column
    """
    profile = get_motif_profile(motifs, use_pseudocount=False)
    score = 0

    for col in profile.T:
        # profile here is normalized, so multiply back by len(motifs)
        counts = col * len(motifs)
        score += len(motifs) - int(np.max(counts))

    return score




def greedy_motif_search(dna_list, k, t):
    """
    Greedy Motif Search based on the pseudocode.
    """
    best_motifs = [dna[:k] for dna in dna_list]

    first_dna = dna_list[0]
    for i in range(len(first_dna) - k + 1):
        motif1 = first_dna[i:i+k]
        motifs = [motif1]

        for j in range(1, t):
            profile = get_motif_profile(motifs, use_pseudocount=True)
            next_motif = most_probable_kmer(dna_list[j], k, profile)
            motifs.append(next_motif)

        if get_score(motifs) < get_score(best_motifs):
            best_motifs = motifs

    return best_motifs
'''
import os

def score(motifs):
    k = len(motifs[0])
    bases = ['A', 'C', 'G', 'T']
    total = 0

    for i in range(k):
        counts = [0, 0, 0, 0]
        for m in motifs:
            counts[bases.index(m[i])] += 1
        total += len(motifs) - max(counts)

    return total


def build_profile(motifs):
    t = len(motifs)
    k = len(motifs[0])
    bases = ['A', 'C', 'G', 'T']
    profile = [[0]*k for _ in range(4)]

    for col in range(k):
        counts = [0]*4
        for m in motifs:
            counts[bases.index(m[col])] += 1
        for b in range(4):
            profile[b][col] = counts[b] / t

    return profile


def probability(pattern, profile):
    bases = ['A', 'C', 'G', 'T']
    p = 1.0
    for i, ch in enumerate(pattern):
        p *= profile[bases.index(ch)][i]
    return p


def profile_most_probable_kmer(text, k, profile):
    best = text[:k]
    best_p = probability(best, profile)

    for i in range(1, len(text) - k + 1):
        kmer = text[i:i+k]
        p = probability(kmer, profile)
        if p > best_p:
            best = kmer
            best_p = p

    return best


def greedy_motif_search(dna, k, t):
    first = dna[0]
    best = [s[:k] for s in dna]

    for start in range(len(first) - k + 1):
        motifs = [first[start:start+k]]

        for i in range(1, t):
            profile = build_profile(motifs)
            new = profile_most_probable_kmer(dna[i], k, profile)
            motifs.append(new)

        if score(motifs) < score(best):
            best = motifs

    return best
'''
if __name__ == '__main__':
    data = read_file('/Users/chankyle/Desktop/bioinformatics/data_set/dataset_30306_9.txt')
    
    
    
    dna_list = ['GGCGTTCAGGCA', 'AAGAATCAGTCA','CAAGGAGTTCGC' ,'CACGTCAATCAC', 'CAATAATATTCG']
    result = greedy_motif_search(data[1].split(" "), 12,25)
    print(" ".join(result))
    
    #profile = get_motif_profile([dna_list[0][2:5], dna_list[1][3:6]])
    #print(profile)
    #print(most_probable_kmer(dna_list[1], 3, result))
    #print(profile_array.T[0].argmax())
    