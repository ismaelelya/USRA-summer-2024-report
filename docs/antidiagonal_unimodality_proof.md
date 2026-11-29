# Antidiagonal unimodality

## Result and scope

For every integer $s\geq2$, the sequence

$$D_s=(a_{1,s-1},a_{2,s-2},\ldots,a_{s-1,1})$$

is weakly unimodal. This proof combines an analytic argument for every
$s\geq97$ with an exact finite verification for $2\leq s\leq96$.
The finite verification is part of the proof. It is independently checked
by bounded-composition dynamic programming; it is not an extrapolation
from the earlier computation through $s=60$.

The code is [antidiagonal_unimodality.py](../computations/antidiagonal_unimodality.py),
and its full certificate is
[antidiagonal_unimodality.json](../computations/results/antidiagonal_unimodality.json).
Run `python3 computations/antidiagonal_unimodality.py` from the project root.
No external unimodality theorem or novelty claim is needed for this argument.

## 1. Binary words

Fix $N=s-1$ and put $f_N(k)=a_{k,N+1-k}$ for $1\leq k\leq N$.
Stars and bars identifies a weak composition of $k$ into $N+1-k$ parts
with a binary word of length $N$, containing $k$ ones: its parts are the
lengths of the runs of ones between successive zeros, including both ends.
Consequently $f_N(k)$ counts the words whose longest run of ones has
length at most $h_k=\lceil k/2\rceil$.

Let $\mathcal F_k$ be this family. Join words in consecutive families when
they differ by changing one zero to one. We first compare family sizes
by counting these edges.

## 2. The increasing part

Fix a word in $\mathcal F_k$. For a zero position $z$, let $L_z$ be the
total length of the one-runs immediately adjoining it, with a missing
run having length zero. Changing $z$ to one creates a run of length $L_z+1$.
It fails to belong to $\mathcal F_{k+1}$ precisely when
$L_z\geq h_{k+1}$. The other runs already satisfy the new bound.

Each run can adjoin at most two zero positions, so
$\sum_z L_z\leq2k$. If $b$ zero positions are forbidden, then

$$b h_{k+1}\leq2k,\qquad
 b\leq\frac{2k}{\lceil(k+1)/2\rceil}<4.$$

Thus $b\leq3$. Every lower word has at least $N-k-3$ allowed upward
edges, while every upper word has at most $k+1$ downward edges. Hence

$$ (N-k-3)f_N(k)\leq(k+1)f_N(k+1). $$

It follows that

$$ f_N(k+1)\geq f_N(k)\quad\text{if }2k\leq N-4. \tag{1}$$

## 3. The decreasing part

Consider a word in $\mathcal F_{k+1}$. If $k$ is odd, the two run bounds
are equal, so changing any one to zero gives a word in $\mathcal F_k$.

If $k=2r$, the upper word has $2r+1$ ones and run bound $r+1$. It has
at most one run of length $r+1$, since two would use $2r+2$ ones.
If such a run exists, deleting any of its $r+1$ ones leaves every run
of length at most $r$. If it does not exist, all deletions are allowed.
Thus every upper word has at least $k/2+1$ allowed downward edges.
Every lower word has at most $N-k$ upward edges. Consequently

$$ (k/2+1)f_N(k+1)\leq(N-k)f_N(k), $$

which gives

$$ f_N(k+1)\leq f_N(k)\quad\text{if }3k\geq2N-2. \tag{2}$$

## 4. Controlling the middle

The established bounded-composition formula gives

$$f_N(k)=U_k-B_k,\qquad U_k=\binom Nk,\qquad
B_k=(N-k+1)\binom{N-h_k-1}{k-h_k-1}.$$

For indices in the middle interval

$$\frac{N-2}{2}<k\leq\frac{2N}{3},$$

we have $h_k+1\geq N/4$ and

$$\frac{B_k}{U_k}
=(N-k+1)\prod_{j=0}^{h_k}\frac{k-j}{N-j}
\leq(N+1)\left(\frac23\right)^{N/4}.$$

Each factor is at most $k/N\leq2/3$. For every integer $N\geq96$,

$$ (N+1)^2(2/3)^{N/4}<1. \tag{3}$$

Here is an exact verification of this uniform bound. For $96\leq N\leq99$,
its left side is at most $10000(2/3)^{24}<1$, since
$167772160000<282429536481$. Increasing $N$ by four multiplies the left
side by

$$\frac23\left(\frac{N+5}{N+1}\right)^2
\leq\frac23\left(\frac{101}{97}\right)^2<1.$$

This proves (3) in all four residue classes. In particular,

$$ B_k<\frac{U_k}{N+1} \tag{4}$$

throughout the middle interval.

We now show that every remaining consecutive comparison has the same
sign as the corresponding strict binomial comparison.

* Suppose $2k<N-1$. If $2k\leq N-4$, use (1). Otherwise $k+1$ lies
  in the middle interval, and

  $$ U_{k+1}-U_k
    =U_{k+1}\frac{N-2k-1}{N-k}
    \geq\frac{U_{k+1}}{N+1}>B_{k+1}.$$

  Since $B_k\geq0$, we obtain $f_N(k+1)>f_N(k)$.

* Suppose $2k>N-1$. If $3k\geq2N-2$, use (2). Otherwise $k$ lies
  in the middle interval, and

  $$ U_k-U_{k+1}
    =U_k\frac{2k+1-N}{k+1}
    \geq\frac{U_k}{N+1}>B_k.$$

  Since $B_{k+1}\geq0$, we obtain $f_N(k)>f_N(k+1)$.

Therefore, if $N$ is even, the sequence increases weakly to $N/2$ and
decreases weakly thereafter. If $N$ is odd, it increases weakly to
$(N-1)/2$ and decreases weakly from $(N+1)/2$ onward. The one comparison
between these two central positions can have either sign without violating
unimodality. This proves the result for every $N\geq96$.

## 5. The finite range

For $1\leq N\leq95$, we evaluate the displayed binomial formula with exact
integers and check that no strict increase occurs after a strict decrease.
For clarity, the finite unimodality check alone is the following standalone
code; the supplied program additionally performs all 4,560 independent
bounded-composition comparisons and checks the local word-degree bounds
exhaustively through $N=14$.

```python
from math import comb

def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0

for N in range(1, 96):
    row = []
    for k in range(1, N + 1):
        h = (k + 1) // 2
        row.append(C(N, k) - (N-k+1)*C(N-h-1, k-h-1))
    decreasing = False
    for a, b in zip(row, row[1:]):
        if b < a:
            decreasing = True
        assert not (decreasing and b > a), (N, row)
```

Every assertion passes. This completes the finite range and hence the proof
for every $s\geq2$.

## Second proof from Theorem 3.1

The report now includes a second proof directly from the closed binomial
formula. It uses no binary-word degree argument. Write

$$a_{n,m}=\binom{n+m-1}{n}(1-p(n,m)),\qquad
p(n,m)=\frac{m\binom{\lfloor n/2\rfloor+m-2}{\lfloor n/2\rfloor-1}}{\binom{n+m-1}{n}}.$$

For fixed n>=2, the ratio

$$\frac{p(n,m+1)}{p(n,m)}=
\frac{(m+1)(m+\lfloor n/2\rfloor-1)}{m(m+n)}<1$$

shows that the relative correction decreases with m. For m>=n+1, this
reduces the ascending comparison to the bound
`(n+1)^2 < 2^(ceil(n/2)+1)` for n>=13, and elementary estimates for n<=12.
For the descending comparisons, a product formula for p(2r,m) and the
identity `p(2r+1,m)=p(2r,m)*(2r+1)/(2r+m)` give the needed bounds.
The cases m=2, m=3, 4<=m<=8, and m>=9 are treated explicitly. The central
correction estimate and the finite certificate for N<96 are shared with
the first proof. Thus this is a second computer-assisted proof, rather
than a claim that the finite verification has been eliminated.

See the block titled **Second proof, using the closed formula** in
[report.tex](../report.tex) and [report.pdf](../report.pdf), pp. 12–13.
The exact rational audit in
[antidiagonal_closed_formula.py](../computations/antidiagonal_closed_formula.py)
checks 14,751 parameter pairs and the constant bounds, saving its domain
and source hash in
[antidiagonal_closed_formula.json](../computations/results/antidiagonal_closed_formula.json).
The audit supports the derivations; the infinite ranges are justified
symbolically in the proof.
