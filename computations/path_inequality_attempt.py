#!/usr/bin/env python3
"""Exact experiments for attempt.tex, separate from the report's audit.

Ordinary coefficients count words with no equal adjacent letters.  Every
root-direction comparison includes the factorial normalization in Conj. 2.24.
New JSON files are refused if they already exist: historical runs stay intact.
"""

import argparse
from collections import Counter
from datetime import datetime, timezone
from functools import lru_cache
from itertools import product
from math import comb, factorial
from pathlib import Path
import hashlib
import json
import platform
import random
import time

from audit import canonical, coefficient, partitions, path_coefficient


def shifted(a, i, j):
    plus, minus = list(a), list(a)
    plus[i] += 1
    plus[j] -= 1
    minus[i] -= 1
    minus[j] += 1
    return tuple(plus), tuple(minus)


def comparison(a, i, j):
    plus, minus = shifted(a, i, j)
    c, cp, cm = coefficient(a), coefficient(plus), coefficient(minus)
    lhs = c*c*a[i]*a[j]
    rhs = cp*cm*(a[i]+1)*(a[j]+1)
    return lhs >= rhs, (c, cp, cm), lhs, rhs


def exhaustive(first, last):
    rows = []
    for n in range(first, last+1):
        path_coefficient.cache_clear()
        begin = time.perf_counter()
        checked = supported = 0
        for a in partitions(n):
            if 2*a[0] > n+1:
                continue  # An unsupported centre cannot give a failure.
            supported += 1
            seen = set()
            for i in range(len(a)):
                for j in range(i+1, len(a)):
                    pair = a[i], a[j]
                    if pair in seen:
                        continue
                    seen.add(pair)
                    ok, cs, lhs, rhs = comparison(a, i, j)
                    checked += 1
                    if not ok:
                        return {'status': 'counterexample', 'n': n, 'alpha': a,
                                'indices': [i, j], 'coefficients': cs,
                                'lhs': lhs, 'rhs': rhs, 'completed_rows': rows}
        row = {'n': n, 'supported_partitions': supported,
               'directions_up_to_symmetry': checked, 'failures': 0,
               'elapsed_seconds': time.perf_counter()-begin}
        rows.append(row)
        print(json.dumps(row), flush=True)
    return {'status': 'no_failure', 'range_inclusive': [first, last],
            'directions': sum(row['directions_up_to_symmetry'] for row in rows),
            'rows': rows,
            'omitted_cases': ['equal indices give equality',
                              'a zero coordinate gives a negative shifted coordinate',
                              'max(alpha) > ceil(n/2) forces a zero factor on the right'],
            'domain': 'all partitions of each n, all distinct pairs of positive part values; equal values require two occurrences'}


def random_directions(trials, seed, first, last):
    rng = random.Random(seed)
    checked = 0
    for trial in range(trials):
        n = rng.randint(first, last)
        m = rng.randint(3, min(20, n))
        cuts = [0] + sorted(rng.sample(range(1, n), m-1)) + [n]
        a = tuple(sorted((cuts[k+1]-cuts[k] for k in range(m)), reverse=True))
        if 2*a[0] > n+1:
            continue
        i, j = rng.sample(range(m), 2)
        ok, cs, lhs, rhs = comparison(a, i, j)
        checked += 1
        if not ok:
            return {'status': 'counterexample', 'trial': trial, 'alpha': a,
                    'indices': [i, j], 'coefficients': cs, 'lhs': lhs, 'rhs': rhs}
        if trial % 500 == 0:
            print(json.dumps({'trial': trial, 'checked': checked}), flush=True)
        if trial % 1000 == 0:
            path_coefficient.cache_clear()
    return {'status': 'no_failure', 'trials': trials, 'checked': checked,
            'seed': seed, 'n_range_inclusive': [first, last],
            'sampling': 'n uniform, m uniform from 3 to min(20,n), a positive composition from uniform cutpoints then sorted, reject unsupported centres, one random ordered pair of distinct indices'}


def slice_coefficients(t, beta):
    return [coefficient((a, t-a)+beta) for a in range(t+1)]


def gamma_coefficients(c):
    """For a symmetric degree-t polynomial, c = sum g_j (xy)^j(x+y)^(t-2j)."""
    t = len(c)-1
    assert c == c[::-1]
    gamma = []
    for a in range(t//2+1):
        gamma.append(c[a]-sum(gamma[j]*comb(t-2*j, a-j) for j in range(a)))
    return gamma


def slices(first, last):
    import sympy as sp
    z = sp.Symbol('z')
    rows = []
    for n in range(first, last+1):
        path_coefficient.cache_clear()
        checked = zero = 0
        begin = time.perf_counter()
        for t in range(2, n+1):
            for beta in partitions(n-t):
                c = slice_coefficients(t, beta)
                if not any(c):
                    zero += 1
                    continue
                g = gamma_coefficients(c)
                assert min(g) >= 0
                p = sp.Poly.from_list(g[::-1], z)
                real_roots = sum(mult for _, mult in sp.intervals(p))
                checked += 1
                if real_roots != p.degree():
                    return {'status': 'non_real_rooted_slice', 'n': n,
                            'two_colour_total': t, 'other_counts': beta,
                            'coefficients': c, 'gamma_coefficients': g,
                            'gamma_degree': int(p.degree()),
                            'gamma_real_roots_with_multiplicity': real_roots,
                            'completed_rows': rows}
        row = {'n': n, 'nonzero_slices_checked': checked,
               'zero_slices': zero, 'elapsed_seconds': time.perf_counter()-begin}
        rows.append(row)
        print(json.dumps(row), flush=True)
    return {'status': 'all_slices_real_rooted', 'range_inclusive': [first, last],
            'nonzero_slices': sum(r['nonzero_slices_checked'] for r in rows),
            'rows': rows, 'method': 'exact rational root isolation of the gamma polynomial, using SymPy intervals; nonnegative coefficients place all real roots at nonpositive values'}


def independent_word_counts(n, m):
    """Direct labelled-colour word enumeration, with no coefficient formula."""
    counts = Counter()

    def visit(prefix, multiplicities):
        if len(prefix) == n:
            counts[tuple(multiplicities)] += 1
            return
        for colour in range(m):
            if not prefix or colour != prefix[-1]:
                multiplicities[colour] += 1
                visit(prefix+[colour], multiplicities)
                multiplicities[colour] -= 1

    visit([], [0]*m)
    assert sum(counts.values()) == m*(m-1)**(n-1)
    return counts


def stronger_properties():
    """Counterexamples to stronger approaches, NOT to Conjecture 2.24."""
    import sympy as sp
    t = sp.Symbol('t')
    direct7 = independent_word_counts(7, 3)
    assert all(c == coefficient(a) for a, c in direct7.items())
    p = sp.Poly(sum(c*(t+3)**a[0]*t**a[1]*(t-2)**a[2]
                    for a, c in direct7.items()), t)
    real_count = sum(mult for _, mult in sp.intervals(p))
    assert p.degree() == 7 and real_count == 5
    direct13 = independent_word_counts(13, 3)
    assert all(c == coefficient(a) for a, c in direct13.items())
    gamma = (6, 5, 0)
    H = sp.zeros(3)
    used = []
    for i in range(3):
        for j in range(i, 3):
            a = list(gamma)
            a[i] += 1
            a[j] += 1
            a = tuple(a)
            c = direct13.get(a, 0)
            assert c == coefficient(a)
            multiplier = ((gamma[i]+2)*(gamma[i]+1) if i == j
                          else (gamma[i]+1)*(gamma[j]+1))
            H[i, j] = H[j, i] = c*multiplier
            used.append({'alpha': a, 'coefficient': c})
    assert H.det() < 0 and sp.trace(H) > 0
    return {'warning': 'Neither example violates the requested coefficient inequality.',
            'not_real_stable': {'path_vertices': 7, 'variables': 3,
                                'substitution': ['t+3', 't', 't-2'],
                                'polynomial_coefficients_descending': [int(v) for v in p.all_coeffs()],
                                'degree': 7, 'number_of_real_roots_with_multiplicity': real_count,
                                'method': 'direct enumeration of 192 proper three-colour words; exact rational root isolation'},
            'not_Lorentzian': {'path_vertices': 13, 'variables': 3,
                              'derivative_multiindex': gamma,
                              'Hessian_divided_by_gamma_factorial': [[int(v) for v in H.row(i)] for i in range(3)],
                              'determinant': int(H.det()), 'trace': int(sp.trace(H)),
                              'coefficients': used,
                              'method': 'direct enumeration of 12288 proper three-colour words; exact Hessian determinant and trace'},
            'sympy_version': sp.__version__}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['exhaustive', 'random', 'slices', 'stronger'])
    parser.add_argument('--first', type=int, default=26)
    parser.add_argument('--last', type=int, default=45)
    parser.add_argument('--trials', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=224224)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Refusing to replace an existing research result: '+str(args.output))
    start = time.perf_counter()
    if args.mode == 'exhaustive':
        data = exhaustive(args.first, args.last)
    elif args.mode == 'random':
        data = random_directions(args.trials, args.seed, args.first, args.last)
    elif args.mode == 'slices':
        data = slices(args.first, args.last)
    else:
        data = stronger_properties()
    result = {'created_utc': datetime.now(timezone.utc).isoformat(),
              'python': platform.python_version(),
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'coefficient_program_sha256': hashlib.sha256(Path(__file__).with_name('audit.py').read_bytes()).hexdigest(),
              'elapsed_seconds': time.perf_counter()-start,
              'mode': args.mode, 'result': data}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps({'output': str(args.output), 'elapsed_seconds': result['elapsed_seconds']}))


if __name__ == '__main__':
    main()
