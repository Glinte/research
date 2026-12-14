# Complete erasure in nearly linear time has atom growth

Let \(E_{n,t}\) count width-n Catalan rows with **complete erasure**
time \(H\le t\) under G. Let \(\beta\) be the
[terminal atom growth rate](terminal-atom-growth.md), defined by
activation of all sites within fixed horizons. Then

\[
 \sup_{K\ge1}\liminf_{n\to\infty} E_{n,Kn}^{1/n}
 =\sup_{K\ge1}\limsup_{n\to\infty} E_{n,Kn}^{1/n}=\beta.       \tag{1}
\]

In particular \(E_{n,\lfloor n f(n)\rfloor}^{1/n}\to\beta\)
for every \(f(n)\to\infty\) with \(f(n)=n^{o(1)}\).
This includes \(n\log n\) time. The
[renewal bound](rank-release-renewal.md) gives a strict base
below four at each fixed K. Its saving can vanish as K increases,
so (1) leaves open whether \(\beta<4\).

## Escape of a random queue

Start the [reversible queue](erasure-law.md#a-random-process-with-the-same-law)
at the empty row. At each step read an independent bit with
probability \(p=z/(1+z)\) of one, for fixed \(z>0\). On one append a
singleton and emit zero. On zero apply G and emit its deletion bit.
Write \(X_t\) for the row and \(W_t=|X_t|\). Then

* If \(z\le1/\beta\), the probability of \(W_t\ge\epsilon t\)
  is exponentially small for each \(\epsilon>0\).
* If \(z>1/\beta\), the probability of \(W_t\le\epsilon t\)
  is exponentially small for some \(\epsilon>0\).

Thus crossing the threshold changes the almost sure lower limit
of \(W_t/t\) from zero to a positive value. This argument leaves
positive recurrence open in the sublinear regime. The finite
stationary law on erodible rows requires convergence of their
full width series.

### Likelihoods from the empty row

Put \(D_t(r)=\sum_m r^m E_{m,t}\), including the empty row.
Use \(\pi_z\) for the independent bit law of odds z and A, B for
the length-t input and output words. On a given output b, every
possible final row x determines exactly one input by running the
queue from the [reflection](reverse-erasure.md) of x on reversed b.
The pairs that work are precisely those ending at empty in reverse.
The reflected initial row must itself erase in the \(t-\#b\)
service steps, with \(\#b\) denoting the number of ones. Indeed
its residual after each service stays a balanced prefix by
[queue composition](lazy-deletion-counting.md), and appending on
the right leaves the prefix intact. For \(b=0^t\) this condition
is also sufficient.

Since \(\#A-\#B=W_t\), the input probability for such a pair
is \(\pi_z(b)z^{|x|}\). Consequently for every \(r>0\),

\[
 \mathbb E_z[(r/z)^{W_t}\mathbf1_{B=b}]
       \le \pi_z(b)D_{t-\#b}(r),                              \tag{2}
\]

with equality at \(b=0^t\). At \(r=z\), \(D_t(z)\) is the
exact maximum likelihood ratio of B relative to independent bits.

An erasure by t activates all sites on ordinary outputs 1 through t.
Indeed the residual is a balanced prefix of the ordinary row, and
at a deletion the outgoing gate of the deleted site preserves its
positivity. Thus \(D_t(r)\le V_{t-1}(r)\) for \(t\ge1\), where V
counts activation as in the atom theorem. For \(r<1/\beta\),

\[
                \log V_{t-1}(r)=O(t^\theta)
                \quad\text{for some }0<\theta<1.              \tag{3}
\]

This follows by summing the [interpolation estimate](terminal-rank-transfer.md#quantitative-growth-for-variable-horizons)
at zero excess with \(4r(\beta/4)^\theta<1\). Hence for \(z<1/\beta\)
one can take \(z<r<1/\beta\) in (2), sum over b, and get an
exponential moment bounded by \(\exp(O(t^\theta))\). In particular
\(W_t=O(t^\theta)\) almost surely. At \(z=1/\beta\), the inequality
\(D_t(z)\le(z/r)^t D_t(r)\) for \(r<z\) gives \(\log D_t(z)=o(t)\)
by taking r up to z. Now \(W_t\ge\epsilon t\) implies either an
upward deviation of \(\#A\) or a downward deviation of \(\#B\)
from pt by at least \(\epsilon t/2\). The independent bit tail
bound and (2) at \(r=z\) prove the first escape assertion.

### A negative deletion polynomial forces escape

Fix \(z>1/\beta\). There are constants \(c,C>0\) such that

\[
 \Pr_z(W_t=m)\le C e^{-ct}\left(1+z^m E_{m,t}\right).          \tag{4}
\]

Choose a negative [deletion polynomial](erasure-law.md) value
\(q(w_*)<0\) at length h. For each row x, let v(x) be its infinite
G deletion record padded with zeros. Write S for bit shift and
P for causal singleton insertion on records. The record update
is S on input zero and P on input one.

Let \(Q(w)\) be the fraction of the t pre-step records beginning
with w. The corresponding post-step fraction differs by at most
\(1/t\). Consider the following tests for each \(|w|<h\).

* Among steps with the specified pre-step property, count inputs
  equal to the specified bit. Use the three pairs
  \((v\text{ begins with }1w,0)\),
  \((Sv\text{ begins with }w,0)\) and
  \((Pv\text{ begins with }w,1)\).
* Among steps whose post-step record begins with w, count outputs
  equal to one.

For each test require the count to differ by at most \(\eta t\)
from the number of selected steps times the independent probability
of the specified bit. All the input tests hold except with
probability \(O_h(e^{-2\eta^2t})\). The selections use only earlier
inputs. For independent output bits and **any fixed final row**,
the same bound applies to the output tests, since reverse simulation
selects using only later outputs. In either direction, a selected
centered bit has conditional exponential moment at argument s at
most \(e^{s^2/8}\), also valid when skipped. This follows by bounding
the second derivative of the log moment by \(1/4\). Iterate, use
\(s=\pm4\eta\) and sum over tests.

For small enough fixed \(\eta\) and large enough t these tests
cannot all pass. In fact the first input count equals the output
count. The other two input counts add to the number of post-step
records beginning with w. Thus, with errors \(O_z(\eta+1/t)\),

\[
\begin{aligned}
 (1-p)Q(1w)&=pQ(w),\\
 Q(w)&=(1-p)(Q(0w)+Q(1w))+p\sum_{P(u)=w}Q(u).
\end{aligned}
\]

Here u has length \(|w|\). Substitution gives exactly the
[recurrence for q](erasure-polynomials.md#one-step) up to those
errors. Starting at \(Q(\varnothing)=1\), finite induction yields
\(Q(w_*)=q(w_*)+O_{z,h}(\eta+1/t)<0\), impossible.

So either some input test fails, or a reverse output test fails.
For each possible final row of width m, charge the failing outputs
their independent probabilities times \(z^m\) by (2)'s proof.
There are at most \(E_{m,t}\) such rows. This proves (4), absorbing
bounded t into C. Summing through \(\epsilon t\) and using
\(E_{m,t}\le4^m\) proves the second escape assertion.

### Hitting every width

Choose an integer \(K>1/\epsilon\) for this z. With probability
tending to one the queue exceeds width n by time Kn. Since one
step increases width by at most one, it must visit n. Hence by (4)

\[
  1-o(1)\le\sum_{t=n}^{Kn}\Pr_z(W_t=n)
       \le C' e^{-cn}(1+z^n E_{n,Kn}).
\]

This gives a lower exponential rate at least \(1/z\) at every
sufficiently large width. Let z decrease to \(1/\beta\). The
upper rate \(\beta\) at every horizon \(t=n^{1+o(1)}\) follows
from the same activation comparison and (3), taking r up to
\(1/\beta\). This proves (1) and the stated limit.

Run `python3 -m unittest test_erasure_traffic` to check (2)
coefficientwise through ten ticks and the record selectors
through width eight.
