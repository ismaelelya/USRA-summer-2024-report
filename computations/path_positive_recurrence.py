#!/usr/bin/env python3
"""Independent, positive-arithmetic check of Conjecture 2.24 in fixed colours.

The Smirnov-word identity is
  (1 - sum_{|S|>=2} (|S|-1) x_S) sum_alpha c(alpha) x^alpha
      = product_i (1+x_i).
Only the previous m degree layers are stored. No floating-point arithmetic is
used. Unsupported centres and transfers through a zero coordinate are automatic.
"""

import argparse
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path
from math import ceil
import hashlib
import json
import platform
import time

from audit import coefficient


def bounded_partitions(n, slots, cap):
    if slots == 1:
        if 0 <= n <= cap:
            yield (n,)
        return
    for a in range((n+slots-1)//slots, min(n, cap)+1):
        for tail in bounded_partitions(n-a, slots-1, a):
            yield (a,)+tail


def three_parts(n):
    for a in range((n+2)//3, (n+1)//2+1):
        rest = n-a
        for b in range((rest+1)//2, min(a, rest)+1):
            yield (a, b, rest-b)


def run(m, max_n, audit_n):
    subsets = [(S, len(S)-1) for k in range(2, m+1)
               for S in combinations(range(m), k)]
    layers = {0: {(0,)*m: 1}}
    digest = hashlib.sha256()
    rows = []
    independent = 0
    for n in range(1, max_n+1):
        begin = time.perf_counter()
        current = {}
        vectors = three_parts(n) if m == 3 else bounded_partitions(n, m, (n+1)//2)
        for a in vectors:
            c = int(a[0] <= 1)
            for S, weight in subsets:
                if any(a[i] == 0 for i in S):
                    continue
                b = list(a)
                for i in S:
                    b[i] -= 1
                b.sort(reverse=True)
                c += weight*layers.get(n-len(S), {}).get(tuple(b), 0)
            assert c > 0, (n, a, c)
            current[a] = c
            if n <= audit_n:
                assert c == coefficient(a), (n, a, c, coefficient(a))
                independent += 1
            digest.update((str(a)+':'+str(c)+'\n').encode())
        checked = equalities = 0
        for a, c in current.items():
            centre_squared = c*c
            seen = set()
            for i in range(m):
                for j in range(i+1, m):
                    if not a[j]:
                        continue
                    pair = a[i], a[j]
                    if pair in seen:
                        continue
                    seen.add(pair)
                    plus, minus = list(a), list(a)
                    plus[i] += 1
                    plus[j] -= 1
                    minus[i] -= 1
                    minus[j] += 1
                    plus.sort(reverse=True)
                    minus.sort(reverse=True)
                    cp = current.get(tuple(plus), 0)
                    cm = current.get(tuple(minus), 0)
                    lhs = centre_squared*a[i]*a[j]
                    rhs = cp*cm*(a[i]+1)*(a[j]+1)
                    checked += 1
                    if lhs < rhs:
                        return {'status': 'counterexample', 'n': n, 'alpha': a,
                                'indices_zero_based': [i, j],
                                'coefficients': [c, cp, cm], 'lhs': lhs, 'rhs': rhs,
                                'completed_rows': rows}
                    equalities += lhs == rhs
        rows.append({'n': n, 'supported_partitions': len(current),
                     'directions_up_to_symmetry': checked,
                     'equalities': equalities,
                     'elapsed_seconds': time.perf_counter()-begin})
        layers[n] = current
        if n-m in layers:
            del layers[n-m]
        if n % 25 == 0 or n == max_n:
            print(json.dumps(rows[-1]), flush=True)
    return {'status': 'no_failure', 'colours': m, 'max_n': max_n,
            'directions': sum(row['directions_up_to_symmetry'] for row in rows),
            'coefficient_cross_checks_against_inclusion_exclusion': independent,
            'cross_check_max_n': audit_n,
            'coefficient_stream_sha256': digest.hexdigest(), 'rows': rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--colours', type=int, default=3)
    parser.add_argument('--max-n', type=int, default=1000)
    parser.add_argument('--audit-n', type=int, default=30)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Refusing to replace an existing result.')
    assert args.colours >= 2
    start = time.perf_counter()
    data = run(args.colours, args.max_n, args.audit_n)
    data['elapsed_seconds'] = time.perf_counter()-start
    result = {'created_utc': datetime.now(timezone.utc).isoformat(),
              'python': platform.python_version(),
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'coefficient_audit_program_sha256': hashlib.sha256(Path(__file__).with_name('audit.py').read_bytes()).hexdigest(),
              'result': data}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps({'output': str(args.output),
                      'directions': data.get('directions'),
                      'elapsed_seconds': data['elapsed_seconds']}), flush=True)


if __name__ == '__main__':
    main()
