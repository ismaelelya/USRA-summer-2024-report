# Source supplied by Ismael in chat on 24 October 2026, attributed to 21 August 2024.
# Preserved as supplied, excluding chat timestamps and the long output/traceback.
# Do not execute main() casually: its requested range is n=1,...,10.
import networkx as nx
import sympy as sp
from itertools import product
from sage.all import Polyhedron, DiGraph, QQ, SymmetricFunctions

def generate_area_sequences(n):
    valid_sequences = []
    def is_valid_sequence(a):
        for i in range(n):
            if not (0 <= a[i] <= n - 1):
                return False
            if not (a[(i + 1) % n] <= a[i] + 1):
                return False
        return True
    for seq in product(range(n), repeat=n):
        if is_valid_sequence(seq):
            valid_sequences.append(seq)
    return valid_sequences

def generate_digraph(area_seq, n):
    edges = []
    for i in range(n):
        for j in range(area_seq[i]):
            source = (i - area_seq[i] + j) % n + 1
            target = i + 1
            edges.append((source, target))
    G = DiGraph(edges)
    return G

def compute_chromatic_symmetric_function(G):
    h = G.to_undirected()
    ff = h.chromatic_symmetric_function()
    return ff

def check_saturation(chromatic_sym_func):
    Sym = SymmetricFunctions(QQ)
    s = Sym.s()
    ff_s = s(chromatic_sym_func)
    L = chromatic_sym_func.expand(12).exponents()
    P = Polyhedron(vertices=L)
    num_integer_points = P.integral_points_count()
    is_saturated = num_integer_points == len(L)
    return is_saturated, P

def main():
    for n in range(1, 11):
        area_sequences = generate_area_sequences(n)
        for seq in area_sequences:
            G = generate_digraph(seq, n)
            chromatic_sym_func = compute_chromatic_symmetric_function(G)
            is_saturated, P = check_saturation(chromatic_sym_func)
            print(f"n = {n}, Sequence = {seq}, Saturated Newton Polytope: {is_saturated}")

if __name__ == '__main__':
    main()
