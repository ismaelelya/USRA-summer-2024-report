#!/usr/bin/env python3
"""Exact audit of the algebra and constants in the second proof.

The infinite ranges are proved in report.tex. These rational checks audit
the identities and estimates; the finite proof certificate is supplied by
antidiagonal_unimodality.py.
"""
from fractions import Fraction
from math import comb
from pathlib import Path
import hashlib
import json
import platform


def correction(n, m):
    r = n // 2
    return Fraction(m * comb(r + m - 2, r - 1), comb(n + m - 1, n))


def main():
    checks = 0
    for n in range(2, 151):
        r, h = n // 2, (n + 1) // 2
        for m in range(2, 101):
            p = correction(n, m)
            assert correction(n, m + 1) / p == Fraction(
                (m + 1) * (m + r - 1), m * (m + n))
            assert correction(n, m + 1) < p
            if n + m - 1 >= 96 and m >= n + 1:
                assert p < Fraction(m - n, m)
            if n + m - 1 >= 96 and m <= n + 1:
                assert p < Fraction(n - m + 2, n + 1) or m == 2
            checks += 1
    assert 14**2 < 2**8 and 15**2 < 2**8
    assert Fraction(4, 85) < Fraction(1, 2)
    assert 12 * Fraction(12, 85)**2 < Fraction(1, 2)
    assert Fraction(1, 2) < Fraction(73, 85)
    assert 9 * Fraction(2, 3)**8 < Fraction(7, 15)
    assert Fraction(108, 125) < Fraction(83, 90)
    output = {
        'python_version': platform.python_version(),
        'identity_and_bound_parameter_pairs': checks,
        'audit_domain': '2<=n<=150, 2<=m<=100',
        'all_checks_pass': True,
        'scope': 'Algebra/constant audit; infinite ranges are justified in the proof.',
        'finite_certificate': 'antidiagonal_unimodality.json',
        'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    target = Path(__file__).resolve().parent / 'results' / 'antidiagonal_closed_formula.json'
    target.write_text(json.dumps(output, indent=2) + '\n')
    print(f'PASS: {checks} exact rational parameter pairs and all constant bounds.')


if __name__ == '__main__':
    main()
