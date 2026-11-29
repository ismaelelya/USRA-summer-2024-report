#!/usr/bin/env python3
"""Finite certificate for antidiagonal unimodality; no floating point.

The accompanying proof handles every N=s-1 >= 96. This program checks
1 <= N < 96 by two independent counting methods, and checks the local
binary-word bounds exhaustively through N=14. It leaves previous outputs
unchanged. Run from the project root with Python 3.
"""

import hashlib
import json
from math import comb
from pathlib import Path
import platform


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def rank_count(N, k):
    h = (k + 1) // 2
    return choose(N, k) - (N - k + 1) * choose(N - h - 1, k - h - 1)


def bounded_composition_count(n, m):
    """Independent sliding-window multiplication of (1+...+z^h)^m."""
    h = (n + 1) // 2
    coefficients = [1] + [0] * n
    for _ in range(m):
        updated = []
        window = 0
        for degree in range(n + 1):
            window += coefficients[degree]
            if degree > h:
                window -= coefficients[degree - h - 1]
            updated.append(window)
        coefficients = updated
    return coefficients[n]


def longest_run(mask, N):
    best = current = 0
    for bit in range(N):
        if mask & (1 << bit):
            current += 1
            best = max(best, current)
        else:
            current = 0
    return best


def check_local_word_bounds(max_N=14):
    words = edges = 0
    for N in range(1, max_N + 1):
        valid = [longest_run(mask, N) <= (mask.bit_count() + 1) // 2
                 for mask in range(1 << N)]
        for mask, allowed in enumerate(valid):
            if not allowed:
                continue
            words += 1
            k = mask.bit_count()
            if 1 <= k < N:
                bad_up = sum(not valid[mask | (1 << bit)]
                             for bit in range(N) if not mask & (1 << bit))
                assert bad_up <= 3, (N, mask, 'up')
            if k >= 2:
                lower = k - 1
                good_down = sum(valid[mask ^ (1 << bit)]
                                for bit in range(N) if mask & (1 << bit))
                minimum = k if lower % 2 else lower // 2 + 1
                assert good_down >= minimum, (N, mask, 'down')
                edges += good_down
    return {'max_N': max_N, 'valid_words': words, 'valid_down_edges': edges}


def main():
    # Base cases for g(N)=(N+1)^2*(2/3)^(N/4), N=96,...,99,
    # followed by its four-step decrease, without fractional arithmetic.
    assert 10000 * 2**24 < 3**24
    assert 2 * 101**2 < 3 * 97**2
    rows = []
    for N in range(1, 96):
        values = [rank_count(N, k) for k in range(1, N + 1)]
        independent = [bounded_composition_count(k, N + 1 - k)
                       for k in range(1, N + 1)]
        assert values == independent, N
        descending = False
        for left, right in zip(values, values[1:]):
            if right < left:
                descending = True
            assert not (descending and right > left), N
        rows.append({'s': N + 1, 'values': values,
                     'modes': [k for k, value in enumerate(values, 1)
                               if value == max(values)],
                     'unimodal': True, 'independent_count_agrees': True})
    output = {
        'python_version': platform.python_version(),
        'proof': 'docs/antidiagonal_unimodality_proof.md',
        'infinite_range': 'N=s-1 >= 96 (proved analytically)',
        'finite_range': '1 <= N < 96, equivalently 2 <= s <= 96',
        'finite_rows': len(rows),
        'all_finite_rows_unimodal': True,
        'independent_count_comparisons': sum(range(1, 96)),
        'local_binary_word_checks': check_local_word_bounds(),
        'threshold_certificate': {
            'base_lhs': 10000 * 2**24, 'base_rhs': 3**24,
            'four_step_lhs': 2 * 101**2, 'four_step_rhs': 3 * 97**2},
        'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'rows': rows}
    target = Path(__file__).resolve().parent / 'results' / 'antidiagonal_unimodality.json'
    target.write_text(json.dumps(output, indent=2) + '\n')
    print(f'PASS: {len(rows)} finite rows; '
          f'{output["independent_count_comparisons"]} independent count comparisons; '
          f'local binary bounds through N=14. Saved {target}.')


if __name__ == '__main__':
    main()
