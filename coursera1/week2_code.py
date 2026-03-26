'''
Minimum skew problem
Input: DNA string
Ouput: Minizing skew among all vaues of i
'''

from week1_code import read_file, rc


def minimum_skew(text):
    skew = 0
    min_skew = 0
    result = [0]
    for i in range(len(text)):
        if text[i] == 'C':
            skew -=1
        elif text[i] == 'G':
            skew +=1
        # Update skew if skew is lower than the min_skew
        # and then result the result to the minimum position
        if skew < min_skew:
            min_skew = skew
            result = [i+1]
        elif skew == min_skew:
            result.append(i+1)
    return result

'''
Hamming Distance Problem
Input: two string with equal length
Output:Hamming distance
'''
def hamming_distance(text1, text2):
    d = 0
    for i in range(len(text1)):
        if text1[i] != text2[i]:
            d+=1
    return d
        

'''
Approximate pattern matching
input: pattern, text and distance
output: position of match
'''
def approx_pattern_matching(pattern, text, d):
    result = []
    l = len(text)
    k = len(pattern)
    for i in range(l-k+1):
        kmer = text[i:i+k]
        if hamming_distance(pattern, kmer) <= d:
            result.append(i)
    return result

def approx_pattern_matching_count(pattern, text, d):
    count = 0
    l = len(text)
    k = len(pattern)
    for i in range(l-k+1):
        kmer = text[i:i+k]
        if hamming_distance(pattern, kmer) <= d:
            count += 1
    return count

'''

'''
def neighbors(pattern,d):
    if d == 0:
        return [pattern]
    if len(pattern) == 1:
        return ["A","T","C","G"]
    
    neighborhood = []
    #print(pattern[1:])
    suffix_neighbor = neighbors(pattern[1:], d)
    #print(pattern[1:])
    for text in suffix_neighbor:
        if hamming_distance(pattern[1:], text) < d:
            for nt in ["A","T","C","G"]:
                neighborhood.append(nt+text)
        else:
            neighborhood.append(pattern[0]+text)
    #print(neighborhood)
    return neighborhood

def frequent_word_with_mismatch_with_rc(text, k, d):
    freq_map = {}
    for i in range(len(text) - k + 1):
        pattern = text[i:i+k]
        for neighbor in neighbors(pattern, d):
            rc_neighbor = rc(neighbor)
            freq_map[neighbor] = freq_map.get(neighbor, 0) + 1
            freq_map[rc_neighbor] = freq_map.get(rc_neighbor, 0) + 1
    max_count = max(freq_map.values())
    return [pattern for pattern, count in freq_map.items() if count == max_count]

def frequent_word_with_mismatch_with_rc(text, k, d):
    pattern = []
    freq_map = {}
    l = len(text)
    for i in range(l-k+1):
        kmer = text[i:i+k]
        neighborhood = neighbors(kmer, d) + neighbors(rc(kmer),d)
        for j in neighborhood:
            if j in freq_map:
                freq_map[j] += 1
            else:
                freq_map[j] = 1
            

    
    max_count = max(list(freq_map.values()))
    for key, value in freq_map.items():
        if value == max_count:
            pattern.append(key)
    #print(max_count)
    return pattern

if __name__ == "__main__":
    path = '/Users/chankyle/Desktop/bioinformatics/data_set/dataset_30278_10 (7).txt'
    data = read_file(path)
    result = frequent_word_with_mismatch_with_rc(data[0],6,2)
    print(result)
    print(" ".join(result))
    