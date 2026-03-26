from week1_code import read_file, rc
from week2_code import neighbors, hamming_distance
from week3_code import most_probable_kmer, get_motif_profile, get_score, entropy 
import random
import math
import copy
def get_random_motifs(dna_list, k, rng=None):
    if rng is None:
        rng = random
    motifs = []
    for dna in dna_list:
        start = rng.randint(0, len(dna) - k)
        motifs.append(dna[start:start+k])
    return motifs


def randomized_motif_search(dna_list, k, t):
    best_motifs = get_random_motifs(dna_list, k)
    while True:
        profile = get_motif_profile(best_motifs, True)
        new_motifs = []
        for dna in dna_list:
            new_motifs.append(most_probable_kmer(dna, k, profile))
        if get_score(new_motifs) < get_score(best_motifs):
            best_motifs = new_motifs
        else:
            return best_motifs

def run_randomIzed_motif_search_n_time(dna_list, k, t, iterations):
    #best_motif = randomized_motif_search(dna_list, k,t)
    best_score = math.inf
    best_motif = None

    for _ in range(iterations):
        new_motif = randomized_motif_search(dna_list,k,t)
        new_score = get_score(new_motif)

        if new_score < best_score:
            best_motif = new_motif
            best_score = new_score
    
    return best_motif

def get_profile_randomly_kmer(text, k, profile, rng=None):
    """
    Randomly choose a k-mer from text using profile-based probabilities as weights.
    """
    if rng is None:
        rng = random

    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}
    kmer_list = []
    proba_list = []

    for i in range(len(text) - k + 1):
        kmer = text[i:i+k]
        prob = 1.0
        for j, base in enumerate(kmer):
            prob *= profile[base_map[base]][j]
        kmer_list.append(kmer)
        proba_list.append(prob)

    # 如果全部 weight 都係 0，退回 uniform random
    if sum(proba_list) == 0:
        return rng.choice(kmer_list)

    return rng.choices(kmer_list, weights=proba_list, k=1)[0]
'''
GibbsSampler(Dna, k, t, N)
    randomly select k-mers Motifs = (Motif1, …, Motift) in each string from Dna
    BestMotifs ← Motifs
    for j ← 1 to N
        i ← Random(t)
        Profile ← profile matrix constructed from all strings in Motifs except for Motifi
        Motifi ← Profile-randomly generated k-mer in the i-th sequence
        if Score(Motifs) < Score(BestMotifs)
            BestMotifs ← Motifs
    return BestMotifs
'''

def gibbs_sampler(dna_list, k, N, seed=None):
    """
    Proper Gibbs sampler:
    - current_motifs: current state
    - best_motifs: best state seen so far
    """
    rng = random.Random(seed)

    current_motifs = get_random_motifs(dna_list, k, rng)
    best_motifs = current_motifs[:]

    current_score = get_score(current_motifs)
    best_score = current_score

    t = len(dna_list)

    for _ in range(N):
        i = rng.randint(0, t - 1)

        # 拎走第 i 個 motif，用其餘 motifs 建 profile
        motifs_except_i = current_motifs[:i] + current_motifs[i+1:]
        profile = get_motif_profile(motifs_except_i, True)

        # 對第 i 條 DNA 抽一個新 k-mer
        new_kmer = get_profile_randomly_kmer(dna_list[i], k, profile, rng)

        # 更新 current state
        old_kmer = current_motifs[i]
        current_motifs[i] = new_kmer

        # 重新計分
        current_score = get_score(current_motifs)

        # 更新 best
        if current_score < best_score:
            best_score = current_score
            best_motifs = current_motifs[:]

    return best_motifs, best_score

def run_gibbs_sampler_many_times(dna_list, k, N, iterations=1000, seed=42):
    """
    Run Gibbs sampler many times and return the best motif set.
    """
    master_rng = random.Random(seed)

    best_motifs = None
    best_score = math.inf

    for _ in range(iterations):
        run_seed = master_rng.randint(0, 10**9)
        motifs, score = gibbs_sampler(dna_list, k, N, seed=run_seed)

        if score < best_score:
            best_score = score
            best_motifs = motifs

    return best_motifs, best_score
        





if __name__ == '__main__':
    
    dna_list = ['CGCCCCTCTCGGGGGTGTTCAGTAAACGGCCA', 'GGGCGAGGTATGTGTAAGTGCCAAGGTGCCAG', 'TAGTACCGAGACCGAAAGAAGTATACAGGCGT', 'TAGATCAAGTTTCAGGTGCACGTCGGTGAACC', 'AATCCACCAGCTCCACGTGCAATGTTGGCCTA']
    data = read_file('/Users/chankyle/Desktop/bioinformatics/data_set/dataset_30309_11 (2).txt')

    result = run_gibbs_sampler_many_times(data[1].split(" "), 15,20, 2000,20)
    print(' '.join(result[0]))
    #print(random.randint(0,2))