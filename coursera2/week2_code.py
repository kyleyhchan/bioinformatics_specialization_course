from week2_code import *
import sys, os
from week1_code import DeBruijn_graph_from_kmer, genome_path,overlap_graph
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from coursera1.week1_code import read_file
import copy, random

"""
    EulerianCycle(Graph)
    form a cycle Cycle by randomly walking in Graph (don't visit the same edge twice!)
    while there are unexplored edges in Graph
        select a node newStart in Cycle with still unexplored edges
        form Cycle’ by traversing Cycle (starting at newStart) and then randomly walking 
        Cycle ← Cycle’
    return Cycle
    
    input = 0: 3
            1: 0
            2: 1 6
            3: 2
            4: 2
            5: 4
            6: 5 8
            7: 9
            8: 7
            9: 6
    output = 6 8 7 9 6 5 4 2 1 0 3 2 6
"""

def eulerian_cycle(graph):
    # ----------
    # Since we are working on Eulerian CYCLE, so you can start with any point you want. 
    # ----------
    temp_graph = {node: neighbors[:] for node, neighbors in graph.items()}
    
    start = next(iter(temp_graph)) # Start with the first key

    stack = [start]
    cycle = []
    
    while stack: # if there are something in the stack
        current = stack[-1]
        
        if temp_graph[current]: # if not empty
            next_node = temp_graph[current].pop() # remove the next stop from the graph
            stack.append(next_node) # add to the stack
        else:
            cycle.append(stack.pop())
    
    return cycle[::-1]
'''
0: 2
1: 3
2: 1
3: 0 4
6: 3 7
7: 8
8: 9
9: 6
'''
def get_in_out_degree(graph):
    result = {}

    # make sure every key node exists
    for key, value in graph.items():
        if key not in result:
            result[key] = [0, 0]   # [in, out]
        result[key][1] = len(value)

        for node in value:
            if node not in result:
                result[node] = [0, 0]
            result[node][0] += 1

    return dict(sorted(result.items()))


def get_start_end_node(degree):
    start_node = None
    end_node = None

    for key, value in degree.items():
        in_degree, out_degree = value

        if out_degree - in_degree == 1:
            start_node = key
        elif in_degree - out_degree == 1:
            end_node = key

    return start_node, end_node


def eulerian_path(graph):
    temp_graph = {node: neighbors[:] for node, neighbors in graph.items()}

    # make sure nodes with only incoming edges also exist in temp_graph
    for neighbors in graph.values():
        for node in neighbors:
            if node not in temp_graph:
                temp_graph[node] = []

    in_out_degree = get_in_out_degree(graph)
    start_node, end_node = get_start_end_node(in_out_degree)

    # if it is actually a cycle, just pick any node with edges
    if start_node is None:
        for node in temp_graph:
            if temp_graph[node]:
                start_node = node
                break

    stack = [start_node]
    path = []

    while stack:
        current = stack[-1]

        if temp_graph[current]:
            next_node = temp_graph[current].pop()
            stack.append(next_node)
        else:
            path.append(stack.pop())

    return path[::-1]

# StringReconstruction(Patterns)
#     dB ← DeBruijn(Patterns)
#     path ← EulerianPath(dB)
#     Text﻿ ← PathToGenome(path)
#     return Text 

def string_reconstruction(k, dna_list):
    graph = DeBruijn_graph_from_kmer(dna_list)
    path = eulerian_path(graph)
    return genome_path(path)
    
def get_graph_from_str(str):
    graph = {}
    for line in str_graph.splitlines():
        if not line:
            continue
        else:

            i = line.index(':')
            key = line[:i]
            value = line[i+2:].split()
            graph[key] = value
    return graph
def get_combination_list(num_list, k):
    result = []
    combination = list(itertools.product(num_list, repeat = k))
    for i in combination:
        result.append("".join(i))
    return result

if __name__ == '__main__':
    import itertools
    four_universal_list = get_combination_list(["0","1"], 7)
    graph = overlap_graph(four_universal_list)
    degree = get_in_out_degree(graph)
    path = eulerian_cycle(graph)
    result = genome_path(path[:-1])
    #for key, value in degree.items():
    #    print(f"{key}: {value}")
    print(result)

    

    
   

