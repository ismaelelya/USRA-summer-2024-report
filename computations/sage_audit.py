"""Corrected SageMath audit, preserving all n vertices and avoiding LattE.

Run from project root:
  sage -python computations/sage_audit.py --max-n 6
The notebook explains why n variables suffice for this symmetric degree-n test.
"""
from sage.all import DiGraph, Graph, Partitions, Polyhedron, QQ, SymmetricFunctions
from sage.env import SAGE_VERSION
import argparse
import hashlib
from itertools import product, permutations
import json
from pathlib import Path
import time
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit import circular_edges, direct_coefficients, dominates


def area_sequences(n):
    for a in product(range(n), repeat=n):
        if all(a[(i+1)%n] <= a[i]+1 for i in range(n)):
            yield a


def digraph(a, retain_isolates=True):
    n = len(a)
    G = DiGraph()
    if retain_isolates:
        G.add_vertices(range(1,n+1))
    G.add_edges([((i-d)%n+1,i+1) for i in range(n) for d in range(1,a[i]+1)])
    assert not retain_isolates or G.order() == n
    return G


def monomial_coefficients(a):
    G = digraph(a)
    f = G.to_undirected().chromatic_symmetric_function()
    return {tuple(int(x) for x in key):int(val)
            for key,val in SymmetricFunctions(QQ).m()(f).monomial_coefficients().items() if val}


def polytope_certificate(coeffs, n):
    """Exact membership of every absent partition orbit in QQ^n.

    Prefix inequalities cheaply certify nonmembership when possible. Only the
    unresolved cases require a rational Polyhedron. None are inferred from a
    lattice-counter crash. Counts include orbit multiplicities.
    """
    support = set(coeffs)
    prefix = [max(sum(a[:r]) for a in support) for r in range(1,n+1)]
    undecided = [tuple(int(x) for x in a) for a in Partitions(n) if tuple(a) not in support
                 and all(sum(a[:r]) <= prefix[r-1] for r in range(1,n+1))]
    holes = []
    if undecided:
        vertices = {p for a in support for p in permutations(a+(0,)*(n-len(a)))}
        P = Polyhedron(vertices=list(vertices),base_ring=QQ)
        holes = [a for a in undecided if P.contains(a+(0,)*(n-len(a)))]
    return {'saturated':not holes, 'missing_lattice_orbits':holes,
            'prefix_bounds':prefix, 'polyhedron_membership_tests':len(undecided)}


def run(max_n=6):
    cache = {}
    rows = []
    results = []
    start = time.perf_counter()
    for n in range(1,max_n+1):
        total = failed = mismatch = lost_isolates = 0
        for a in area_sequences(n):
            total += 1
            edges = circular_edges(a)
            key = (n,edges)
            if key not in cache:
                c = monomial_coefficients(a)
                d = direct_coefficients(n, edges)
                assert c == d, (a,c,d)
                cache[key] = (c,polytope_certificate(c,n))
            c, certificate = cache[key]
            failed += not certificate['saturated']
            lost = digraph(a,False).order() != n
            lost_isolates += lost
            results.append({'n':n,'area_sequence':list(a),'edges_zero_based':edges,
                            'ordinary_monomial_coefficients':{','.join(map(str,k)):v for k,v in c.items()},
                            'historical_constructor_drops_vertices':lost, **certificate})
        row = {'n':n,'area_sequences':total,'saturation_failures':failed,
               'historical_constructor_drops_vertices':lost_isolates}
        rows.append(row)
        print(row,flush=True)
    return {'sage_version':SAGE_VERSION, 'max_n':max_n,
            'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'seconds':time.perf_counter()-start,'summary':rows,'results':results}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--max-n',type=int,default=6)
    args = p.parse_args()
    result = run(args.max_n)
    out=Path('computations/results');out.mkdir(exist_ok=True,parents=True)
    (out/'sage_circular_checks.json').write_text(json.dumps(result,indent=2)+'\n')
