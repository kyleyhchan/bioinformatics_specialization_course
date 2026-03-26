
import sys
import os
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from coursera1.week1_code import read_file
import copy

def string_composition(k, text):
    return [text[i:i+k] for i in range(len(text)-k+1)]

def genome_path(dna_list):
    result = dna_list[0]
    for i in dna_list[1:]:
        result += i[-1]
    return result

def overlap_graph(dna_list):

    result = {}
    for i in range(len(dna_list)):
        suffix = dna_list[i][1:]
        
        for j in range(len(dna_list)):
            pre = dna_list[j][:-1]

            if suffix == pre and dna_list[i]!=dna_list[j]:


                if dna_list[i] in result:
                    result[dna_list[i]].append(dna_list[j])
                else:
                    result[dna_list[i]] = [dna_list[j]]
    return result
import itertools
def get_combination_list(num_list, k):
    result = []
    combination = list(itertools.product(num_list, repeat = k))
    for i in combination:
        result.append("".join(i))
    return result

def DeBruijn_graph(k, text):
    result = {}
    for i in range(len(text)-k+1):
        kmer = text[i:i+k]
        per = kmer[:-1]
        suf = kmer[1:]
        if per in result:
            result[per].append(suf)
        else:
            result[per] = [suf]
    return result

def DeBruijn_graph_from_kmer(dna_list):
    result = {}
    for dna in dna_list:
        pre = dna[:-1]
        suf = dna[1:]
        if pre in result:
            result[pre].append(suf)
        else:
            result[pre] = [suf]
    return dict(sorted(result.items()))

if __name__ == '__main__':
    data = read_file('/Users/chankyle/Desktop/bioinformatics/coursera2/dataset/dataset_30184_8.txt')
    text = 'CAATCCAAC'
    k = 5
    dna_list = ['GAGG', 'CAGG', 'GGGG', 'GGGA', 'CAGG', 'AGGG', 'GGAG']

    #import itertools
    #four_universal_list = get_combination_list(["0","1"], 4)
    #result = overlap_graph(four_universal_list)
    #for key, value in result.items():
    #    print(f"{key} : {value}")


    result = DeBruijn_graph_from_kmer(data[0].split(" "))
    print(result)

    with open('/Users/chankyle/Desktop/bioinformatics/coursera2/answer/DeBruijn_graph_from_kmer.txt', 'w') as f:
        for key, value in result.items():
            edge = " ".join(value)
            f.write(f"{key}: {edge}")
            f.write("\n")
            
    


    


    