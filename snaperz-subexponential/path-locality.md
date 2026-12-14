# Locality limits for directed path potentials

Even with independent scales on every directed
[reflection path](path-potential.md), the four functions cannot
all be sums of terms reading fewer than
\(\lfloor(n-1)/4\rfloor\) individual bits of the Dyck word or its
prefix parities. The bits may be mixed, at arbitrary distances,
with any number of summands. This holds over the rationals and
over the full counting ring \(\mathbb Z/2^{2n+1}\).
There is a separate bound for functions of augmented particle gaps.

## The endpoint equations cannot all continue

For a fixed layer L form the two residuals
\[
  G(x)=g_L(x)-g_{\bar L}(Lx),\qquad
  F(x)=f_L(x)-2g_L(x)-f_{\bar L}(Lx).
\]
They vanish on every active layer. At the packed root with L=V,
the boundary has \(f_V(r)=0\), so
\[
                F(r)+2G(r)=-2p_n-\epsilon_n.
\]
This is nonzero even in the counting ring since
\(0<2p_n+\epsilon_n<2^{2n+1}\).

At the far endpoint y take its idle layer L. There
\(g_L(y)=1\) and \(f_L(y)=\epsilon_n\). The walk from
\((y,\bar L)\) retraces the path to \((r,V)\). Therefore
\(f_{\bar L}(y)=2(p_n-1)g_{\bar L}(y)\).
Both residuals cannot vanish at y, since that would give
\(\epsilon_n=2p_n\). This argument applies also to the one-vertex
case.

On a cube of d independent choices about either endpoint, if
every nonempty choice activates L, some residual restricts to
a nonzero multiple of the origin indicator. Its full mixed
difference is nonzero. A sum of arbitrary functions of fewer
than d choices has zero full mixed difference, by cancellation
of each term in one missing variable. This uses no division.

## A cube of Dyck words at the root

Number the bits from one. Put \(d=\lfloor(n-1)/4\rfloor\) and
start at \(1^n0^n\). For each \(i=0,\ldots,d-1\), one independent
change moves a pair of ones beginning at
\(j=n-4d+2+4i\) to a pair of zeros beginning at \(n+2+4i\).
With all changes, putting \(c=n-4d\ge1\), the word is
\[
   1^{c+1}(0011)^{d-1}001\,0(1100)^{d-1}11\,0^{c+1}
\]
for \(d\ge1\). This is Dyck, and every partial choice has at
least as many ones in each prefix. At the earliest changed j the
three letters at \(j-2,j-1,j\) are 110. Their first particle has
rank \(j-2\equiv n\bmod 2\), so V fires.

Each change affects just two prefix parities, the first position
of each moved pair, and all these positions have distance at
least four. A [V output parity](parity-layers.md) at t reads
input parities in \([t-2,t+1]\). Thus it depends on at most
one choice. An output Dyck bit combines two adjacent output
parities, using \([t-3,t+1]\). The only possible double
dependence uses both extreme positions. But dependence on the
left extreme requires \(P_{t-2}=n\bmod 2\) for the toggle at
\(t-1\), and dependence on the right extreme requires the opposite
for the toggle at t. The intervening parities are fixed in this
case. Thus each coordinate used by the residual reads at most
one choice and the mixed difference gives the bound.

For smaller precision this proof still works whenever
\(2^b\) does not divide \(2p_n+\epsilon_n\). It does not apply
to a general weighted automaton or to an individual gap reading,
since a gap can inspect many bits.

## Augmented gaps at the far endpoint

Allow one reading to return a whole gap and the sum of the
preceding gaps. Let d be the number of nonempty pairs of the
idle layer at the far endpoint. Each such pair has form
\((a,b)\) with \(a\ge2\). Independently replace it by
\((1,a+b-1)\). This can only decrease prefix sums and preserves
the pair total, hence stays in the gap domain. The pair is now
active, changing to \((0,a+b)\) under L. On either input or
image every augmented gap therefore reads at most one choice.
The interaction order must be at least d.

This last bound is conditional on the actual endpoint. For
example d is 7, 11, 8 at widths 47, 49, 50 and only 3 at 62.
It does not establish a uniform asymptotic lower bound for
augmented gaps.

The [saved endpoints](results/path-endpoints.csv) cover widths
1–69 and even widths 70–98. The largest d in this range is 20,
at widths 90 and 94. Each row gives the period, epsilon, d and
the entire gap list in rank order. These give the same physical
counts as the [data audit](data/README.md#length-94-recount).
Reproduce the rows with

    g++ -O3 -std=c++17 layer_clock.cpp -o /tmp/snaperz-layers
    python3 path_locality.py /tmp/snaperz-layers $(seq 1 69) $(seq 70 2 98) | cmp - results/path-endpoints.csv

The original calculation used two parity planes even at even
width. The reproduction uses [paired layers](paired-layers.md)
at even width. It repeats the computation capped one row before
the idle step. In the paired case that idle test belongs to V,
so decoding uses the new bond parity after U.

Run `python3 -m unittest test_path_locality`. The
[cube constructors](path_locality.py) are tested for all
choices at the root through width 32, at every idle state through
width eight, and on selected literal endpoints.
