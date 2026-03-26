# read file
def read_file(path):
    data = []
    with open(path, 'r') as f:
        lines = f.readlines()
    
    for line in lines:
        data.append(line.strip())
    return data


#PatternCount
def pattern_count(text,pattern):
    count = 0
    l = len(text)
    k = len(pattern)
    for i in range(l-k+1):
        if text[i:i+k] == pattern:
            count+=1
    return count
'''
Better Frequent Words
input: text and k
output: list of patterns
'''
def frequent_words(text, k):
    patterns = []
    freq_map = {}
    l = len(text)
    for i in range(l-k+1):
        kmer = text[i:i+k]
        if kmer in freq_map:
            freq_map[kmer] += 1
        else:
            freq_map[kmer] = 1
    for kmer, count in freq_map.items():
        if count == max(list(freq_map.values())):
            patterns.append(kmer)
    return patterns

def rc(seq):
    rc_map = {"A":"T","T":"A","C":"G","G":"C"}
    result = ''
    for i in seq:
        result+= rc_map[i]
    return seq[::-1]
'''
Pattern Matching Problem
input: Pattern and text
output: positive of the match
'''
def pattern_match(pattern, text):
    l = len(text)
    k = len(pattern)
    match = []
    for i in range(l-k+1):
        kmer = text[i:i+k]
        if pattern == kmer:
            match.append(i)
    return match


'''
FindClumps(Text, k, L, t)
    Patterns ← an array of strings of length 0
    n ← |Text|
    for every integer i between 0 and n − L
        Window ← Text(i, L)
        freqMap ← FrequencyTable(Window, k)
        for every key s in freqMap
            if freqMap[s] ≥ t
                append s to Patterns
    remove duplicates from Patterns
    return Patterns
'''
def clump_finding(text,k,l,t):
    pattern = []
    
    text_len = len(text)
    for i in range(text_len-l+1):
        freq_map = {}
        window = text[i:i+l]
        for j in range(l-k+1):
            kmer = window[j:j+k]
            if kmer in freq_map:
                freq_map[kmer] += 1
            else: 
                freq_map[kmer] = 1
        for kmer, count in freq_map.items():
            if count >= t:
                pattern.append(kmer)
    return list(set(pattern))

from collections import defaultdict
def clump_finding_fast(text, k, L, t):
    n = len(text)
    if n < L or L < k:
        return []

    w = L - k + 1  # number of k-mers in a window
    counts = defaultdict(int)
    hits = set()

    # build counts for the first window
    window0 = text[:L]
    for j in range(w):
        kmer = window0[j:j+k]
        counts[kmer] += 1

    # collect hits from first window
    for kmer, c in counts.items():
        if c >= t:
            hits.add(kmer)

    # slide window across genome
    for i in range(1, n - L + 1): # next window
        # k-mer leaving (starts at i-1)
        out_kmer = text[i-1:i-1+k] #上一個kmer, 郁左一個space 所以要係個map度整走佢
        counts[out_kmer] -= 1
        if counts[out_kmer] == 0:
            del counts[out_kmer]

        # k-mer entering (starts at i + L - k)
        # 加入最後一個kmer
        in_start = i + L - k
        in_kmer = text[in_start:in_start+k]
        counts[in_kmer] += 1

        # only the entering k-mer can newly reach threshold
        if counts[in_kmer] >= t:
            hits.add(in_kmer)

    return list(hits)

if __name__ == '__main__':
    
    data = read_file('/Users/chankyle/Desktop/bioinformatics/data_set/E_coli.txt')

    result = clump_finding_fast(data[0], 9, 500, 3)
    print(len(result))