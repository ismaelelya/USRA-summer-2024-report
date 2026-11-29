#!/usr/bin/env python3
"""Certificates for the partial proofs and failed stronger approaches in attempt.tex."""

from datetime import datetime, timezone
from math import factorial, prod
from pathlib import Path
import hashlib
import json
import platform
import sympy as sp

from audit import coefficient, partitions


def main():
    out = Path('computations/results/path_attempt_certificates.json')
    if out.exists():
        raise FileExistsError('Refusing to overwrite a certificate: '+str(out))
    u, C, E, F, p = sp.symbols('u C E F p')
    B = u+C
    V, W = C*C-2*E, C**3-3*C*E+3*F
    L = 2*u*C+2*E
    K = 4*L+6*u-8
    A = L*L+2*B*B*(B-1)-2*u**3-2*W+4*u*u+4*V-2*B
    D = (16*C*C*(2*u*u-3*u-1)
         +16*C*(3*u*u-6*u+1)+4*(5*u*u-20*u+16)
         +16*((4*u-3)*C*E+(6*u-4)*E+2*E*E+3*F))
    assert sp.expand(K*K-8*A-D) == 0
    R = 4*p*p+K*p+A
    assert sp.expand(sp.diff(R, p, 2)*R-sp.diff(R, p)**2
                     +32*p*p+8*K*p+D) == 0
    rows = []
    for b in range(2, 31):
        count = 0
        for beta in partitions(b):
            beta_factorial = prod(factorial(x) for x in beta)
            S2, S3 = sum(x*x for x in beta), sum(x**3 for x in beta)
            q = b*(b+2)-S2
            r = (b*b-S2)**2+2*b*b*(b-1)-2*S3+4*S2-2*b
            fs = [factorial(b), factorial(b-1)*q, factorial(b-2)*r//2]
            assert factorial(b-2)*r % 2 == 0
            for defect, f in enumerate(fs):
                a = b+1-defect
                assert f == beta_factorial*coefficient((a,)+beta), (a,beta,defect)
                count += 1
        rows.append({'B': b, 'coefficient_identities_checked': count})
    t = sp.Symbol('t')
    polynomial = sp.Poly(96*t**7+224*t**6-631*t**5-1173*t**4
                         +1588*t**3+1512*t*t-1404*t-108, t)
    chain = []
    for term in sp.sturm(polynomial.as_expr(), t):
        f = sp.Poly(term, t)
        _, f = f.clear_denoms()
        _, f = f.primitive()  # positive gcd; leading signs are preserved
        chain.append({'degree': int(f.degree()),
                      'coefficients_descending': [int(c) for c in f.all_coeffs()],
                      'leading_sign': int(sp.sign(f.LC()))})
    positive_signs = [term['leading_sign'] for term in chain]
    negative_signs = [term['leading_sign']*(-1)**term['degree'] for term in chain]
    variation = lambda ss: sum(a != b for a,b in zip(ss,ss[1:]))
    assert variation(negative_signs)-variation(positive_signs) == 5
    result = {'created_utc': datetime.now(timezone.utc).isoformat(),
              'python': platform.python_version(), 'sympy': sp.__version__,
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'audit_program_sha256': hashlib.sha256(Path(__file__).with_name('audit.py').read_bytes()).hexdigest(),
              'two_gap_formula': {'B_range_inclusive': [2,30],
                                  'rows': rows,
                                  'coefficient_identities_checked': sum(r['coefficient_identities_checked'] for r in rows),
                                  'D_decomposition_symbolically_checked': True,
                                  'logarithmic_second_derivative_identity_checked': True},
              'stability_obstruction': {'primitive_Sturm_chain': chain,
                                       'signs_at_negative_infinity': negative_signs,
                                       'signs_at_positive_infinity': positive_signs,
                                       'variations': [variation(negative_signs), variation(positive_signs)],
                                       'number_of_real_roots': 5}}
    with out.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps({'output': str(out),
                      'coefficient_identities_checked': result['two_gap_formula']['coefficient_identities_checked']}))


if __name__ == '__main__':
    main()
