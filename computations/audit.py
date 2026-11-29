#!/usr/bin/env python3
"""Exact, dependency-free CSF checks; all coefficients are ordinary monomial coefficients.

Run: python3 computations/audit.py --max-n 25
This independently reconstructs checks; it is not the missing historical program.
"""
import argparse
import ast
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import hashlib
import json
import platform
import re
import time


def partitions(n, cap=None):
    if n == 0:
        yield ()
        return
    for a in range(min(n, n if cap is None else cap), 0, -1):
        for tail in partitions(n-a, a):
            yield (a,) + tail


def canonical(a):
    return tuple(sorted((x for x in a if x), reverse=True))


@lru_cache(None)
def path_coefficient(a):
    """Labelled-run inclusion-exclusion, with integer-scaled convolution."""
    if any(x < 0 for x in a):
        return 0
    if not a:
        return 1
    n = sum(a)
    if 2*max(a) > n+1:
        return 0
    dp = [1]
    for count in a:
        nxt = [0]*(len(dp)+count)
        for b, val in enumerate(dp):
            for blocks in range(1, count+1):
                nxt[b+blocks] += (val * (-1)**(count-blocks)
                                 * comb(count-1, blocks-1)
                                 * comb(b+blocks, blocks))
        dp = nxt
    return sum(dp)


def coefficient(a):
    if any(x < 0 for x in a):
        return 0
    return path_coefficient(canonical(a))


def direct_coefficients(n, edges):
    """Enumerate stable SET partitions; convert to ordinary m_lambda coefficients.

    Restricted growth strings enumerate each set partition once. A partition with
    r_s colour classes of size s contributes product_s r_s!, not n!/alpha!.
    """
    before = [set() for _ in range(n)]
    for u, v in edges:
        before[max(u, v)].add(min(u, v))
    colours = [-1]*n
    counts = Counter()

    def visit(v, used):
        if v == n:
            sizes = Counter(colours)
            counts[canonical(sizes.values())] += 1
            return
        forbidden = {colours[u] for u in before[v]}
        for c in range(used+1):
            if c not in forbidden:
                colours[v] = c
                visit(v+1, max(used, c+1))
        colours[v] = -1
    visit(0, 0)
    return {a: val * prod(factorial(m) for m in Counter(a).values())
            for a, val in counts.items()}


def quadratic_formula(family, n, a):
    b = a[1:]
    k = n//2
    denominator = prod(factorial(x) for x in b)
    if family == 'path':
        if n % 2:
            return factorial(k)//denominator
        return factorial(k-1)*(k*(k+2)-sum(x*x for x in b))//denominator
    if n % 2:
        return n*factorial(k-1)*((k+1)**2-sum(x*x for x in b))//denominator
    return 2*factorial(k)//denominator


def root_checks(max_n):
    rows = []
    for n in range(1, max_n+1):
        checked = 0
        lc_fail = []
        ulc_fail = []
        for a in partitions(n):
            padded = a+(0,)
            c = coefficient(a)
            seen = set()
            for i in range(len(padded)):
                for j in range(i+1, len(padded)):
                    ai, aj = padded[i], padded[j]
                    if not ai or not aj:
                        continue  # one shifted vector is negative: RHS=0
                    pair = (ai, aj)
                    if pair in seen:
                        continue  # equal-value coordinates are equivalent
                    seen.add(pair)
                    plus = list(padded)
                    minus = list(padded)
                    plus[i] += 1
                    plus[j] -= 1
                    minus[i] -= 1
                    minus[j] += 1
                    rhs = coefficient(tuple(plus))*coefficient(tuple(minus))
                    checked += 1
                    if c*c < rhs:
                        lc_fail.append({'alpha':a, 'i':i, 'j':j, 'c':c, 'rhs':rhs})
                    # Coefficients divided by multinomial(n; alpha).
                    if c*c*ai*aj < rhs*(ai+1)*(aj+1):
                        ulc_fail.append({'alpha':a, 'i':i, 'j':j, 'c':c, 'rhs':rhs})
        row = {'n':n, 'partitions':sum(1 for _ in partitions(n)),
               'nontrivial_directions_up_to_symmetry':checked,
               'log_concavity_failures':lc_fail, 'ultra_log_concavity_failures':ulc_fail}
        rows.append(row)
        print(json.dumps({k:v for k,v in row.items() if not k.endswith('failures')})
              + ' failures='+str((len(lc_fail),len(ulc_fail))), flush=True)
    return rows


def bounded_count(n, k):
    h = (n+1)//2
    dp = [1]+[0]*n
    for _ in range(k):
        dp = [sum(dp[t-j] for j in range(min(h, t)+1)) for t in range(n+1)]
    return dp[n]


def circular_edges(a):
    n = len(a)
    assert all(0 <= x < n for x in a)
    assert all(a[(i+1)%n] <= a[i]+1 for i in range(n))
    return tuple(sorted({tuple(sorted(((i-d)%n, i)))
                         for i, x in enumerate(a) for d in range(1, x+1)}))


def dominates(a, b):
    aa = list(a)+[0]*len(b)
    bb = list(b)+[0]*len(a)
    return all(sum(aa[:i]) >= sum(bb[:i]) for i in range(1, max(len(a),len(b))+1))


def saturation_audit():
    records = []
    summary = defaultdict(Counter)
    cache = {}
    for number, line in enumerate(Path('output saturation.txt').read_text().splitlines(), 1):
        m = re.fullmatch(r'n = (\d+), Sequence = (\(.*\)), Saturated Newton Polytope: (True|False)', line)
        assert m, (number, line)
        n, a, historical = int(m[1]), ast.literal_eval(m[2]), m[3] == 'True'
        assert len(a) == n
        edges = circular_edges(a)
        key = (n, edges)
        if key not in cache:
            coeffs = direct_coefficients(n, edges)
            support = set(coeffs)
            maximal = [x for x in support if not any(y != x and dominates(y,x) for y in support)]
            # If there is a unique maximum, its permutahedron is EXACTLY the
            # Newton polytope. Enumerate every lattice orbit in that polytope.
            if len(maximal) == 1:
                top = maximal[0]
                missing = [b for b in partitions(n) if dominates(top,b) and b not in support]
                status = 'saturated' if not missing else 'not_saturated'
            else:
                top = None
                # Prefix inequalities valid for every support vector and every
                # coordinate permutation separate all absent lattice orbits in
                # these small graphs. This is an exact certificate, not an LP
                # using floating point and not a guessed permutahedron.
                bounds = [max(sum(x[:r]) for x in support) for r in range(1,n+1)]
                missing = [b for b in partitions(n) if b not in support
                           and all(sum(b[:r]) <= bounds[r-1] for r in range(1,n+1))]
                status = 'saturated' if not missing else 'requires_convex_hull_check'
            cache[key] = {'support_partitions': sorted(support, reverse=True),
                          'dominance_maxima':maximal, 'unique_maximum':top,
                          'missing_lattice_orbits':missing, 'actual_status':status}
        row = {'line':number,'n':n,'area_sequence':a,'edges_zero_based':edges,
               'historical_flag':historical, **cache[key]}
        records.append(row)
        summary[n]['records'] += 1
        summary[n]['historical_'+str(historical)] += 1
        summary[n][row['actual_status']] += 1
    return {'summary':dict(summary), 'records':records,
            'note':'Historical graph construction and predicate unavailable; new interpretation is explicit.'}


def small_checks():
    results = []
    for n in range(1, 9):
        path = direct_coefficients(n, [(i,i+1) for i in range(n-1)])
        assert all(path.get(a,0) == coefficient(a) for a in partitions(n))
        for a in path:
            if a[0] == (n+1)//2:
                assert path[a] == quadratic_formula('path',n,a), (n,a,path[a])
        if n >= 3:
            cycle = direct_coefficients(n, [(i,i+1) for i in range(n-1)]+[(0,n-1)])
            for a in cycle:
                if a[0] == n//2:
                    assert cycle[a] == quadratic_formula('cycle',n,a), (n,a,cycle[a])
        results.append({'n':n,'path_formula':True,'extremal_formulas':True})
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--max-n', type=int, default=25)
    args = parser.parse_args()
    out = Path('computations/results');out.mkdir(parents=True,exist_ok=True)
    start = time.perf_counter()
    result = {'python':platform.python_version(), 'software':'Python standard library',
              'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'small_direct_enumeration':small_checks(), 'path_checks':root_checks(args.max_n)}
    result['elapsed_seconds'] = time.perf_counter()-start
    (out/'path_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    sat = saturation_audit()
    (out/'circular_saturation.json').write_text(json.dumps(sat,indent=2)+'\n')
    print('SATURATION SUMMARY',sat['summary'],flush=True)
    sequences = {'a_n_k':{str(n):[bounded_count(n,k) for k in range(2,11)] for n in range(0,26)},
                 'partition_support_b_n':[sum(a[0] <= (n+1)//2 for a in partitions(n)) if n else 1
                                          for n in range(26)],
                 'antidiagonals':{str(s):[bounded_count(n,s-n) for n in range(1,s)] for s in range(2,61)}}
    sequences['nonunimodal_antidiagonals'] = []
    for s, vals in sequences['antidiagonals'].items():
        decreasing = False
        for a,b in zip(vals, vals[1:]):
            if b<a: decreasing = True
            if b>a and decreasing:
                sequences['nonunimodal_antidiagonals'].append(int(s))
                break
    (out/'sequences.json').write_text(json.dumps(sequences,indent=2)+'\n')


if __name__ == '__main__':
    main()
