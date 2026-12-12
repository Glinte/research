# Counting short positive markers

Let $s(q)$ denote the [stopped marker](peak-gap-code.md) time of a
positive composition q of width k. For nonnegative d we count

* compositions starting with one for which $s(q)\le k+d$,
* all compositions satisfying the same bound,
* the minimum successful time and one witness, when the count is
  positive.

The deterministic bit cost including preprocessing is at most

$$
   \operatorname{poly}(k+d)\binom{k+d-1}{d}.
$$

In particular this is subexponential in k for $d=o(k)$. This counts
witnesses in the [two-sided projection problem](peak-gap-double.md).
No bound of this kind on the duration of a canonical lap is assumed.

## Two pruning tests

Each marker step removes at most one unit of mass. Hence a successful
word is obtained by adding at most d units to the k singletons. Also,
increasing its *first* occupancy by h simply prepends h transfers to
the marker record. The first h sweeps each transmit a unit through
the entire positive tail and remove it at the last site. Thus a
successful word beginning with one contributes $k+d-s(q)+1$ to the
unrestricted count.

Every prefix x of q satisfies $s(x)\le s(q)$. To see this, write the
current word as $x\Vert z$ and follow the marker on x. While its
suffix z is nonempty, use the last output of the isolated sweep on x.

* At zero, the suffix is swept as it stands.
* At one, shorten x by one and sweep the suffix with a singleton
  prepended.
* Above one, decrease that output by one and sweep the suffix with
  its first occupancy increased by one.

In all cases the last output of this suffix undergoes the ordinary
marker rule. Thus the evolving word contains the evolving x as an
initial segment. When z empties the two evolutions coincide. This
also proves the assertion when an initial segment temporarily has
zero occupancies.

Enumerate the added units from left to right, omitting the first site.
Reject a partial word as soon as its marker cannot finish by the
deadline, using the surviving width as a lower bound on remaining
time. Before this pruning, there are at most
$\binom{k+d-1}{d}$ leaves by stars and bars. There are at most k
times as many nodes as leaves and each test uses $O(k(k+d))$
coordinates. The counters have polynomial bit length.

## Extremal positive lengths

Write $J_t$ for the largest width with a successful word at time
limit t. Start with $k=t$ and decrease k until the count at
$d=t-k$ is positive. Let N count the witnesses at that width,
including arbitrary first occupancies. The binomial bound applies
with $k=J_t$ up to a polynomial factor when $J_t>t/2$.

```
t       15 16 17 18 19 20 21 22 23 24 25 26  27  28
J_t     11 11 12 12 15 15 15 18 19 19 19 19  19  19
N        1  5  7 21  7 28 78  7  1  4 21 58 141 353

t       29 30 31 32 33 34 35 36  37 38 39 40 41 42 43 44
J_t     20 22 22 25 25 25 27 27  27 28 30 30 30 33 33 33
N       21 11 41  1  3 13 28 70 192  1  1  5 20  3  7 11
```

For example $J_{32}=25$ and there is only one witness. It starts
with one and is fixed by the [gap involution](orbit-method-scattering.md)
because the involution preserves the width and time.

## Checks

Build with `c++ -std=c++17 -O3 orbit_method_clock.cpp -o /tmp/clock`.
Run `/tmp/clock 25 7`. The output gives k, d, nodes visited, count
beginning with one, total count, minimum successful time (or -1)
and the parts of a witness. This recursive implementation limits
$k+d$ to 10000 and uses exact counters. Run
`python3 -m unittest test_orbit_method_clock` for direct comparison
against the gap dynamics on all compositions through mass 12,
selected larger witnesses and input guards.
