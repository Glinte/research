# When the right tail can be folded into one cell

Let n=l+k, l>=1, k>=2. Keep the first l cells and replace the
remaining k cells by their total. Write this map as F. On the
shorter word use the same ordinary sweep, now with mass n at width
l+1. This is a spatial projection, distinct from keeping the
[first particles](all-one-projection.md).

* For every even n>=4, k=2 works on the **whole alternating sector**.
  In particular the ordinary root of mass n at width n-1 has period
  p_n and its orbit decodes to the full canonical orbit.
* On the canonical orbit all other choices fail, with one family
  still possible. The only other candidates have k=4 and 8 dividing l.
  They include genuine successes at n=12 and 20 and late failures at
  n=60 and 68.
* Within that family a test on the folded orbit with one clock
  modulo six gives the exact first failure from the all-one state.
  If there is none it gives p_n and the midpoint bit. The test
  still traverses the folded interval.

## 1. The local criterion

The inverse sweep commutes with folding at x exactly when the pattern

    x_(l-1)>0,    x_l=0,    some x_j>0 with j>l                     (1)

is absent. The inverse sweep inside the tail preserves its total and
whether its head is zero. At the boundary, a positive left entry is
changed to one if the right is zero and increased by one otherwise.
The two tests of the right entry disagree just in (1). When they
agree the new tail total is determined by conservation, and the rest
of the inverse gates agree. When they disagree the resulting prefix
totals already differ.

For k=2 the pattern cannot occur in either [even sector](defect-front.md).
In the staggered sector the final cell is zero. In the aligned sector
a terminal one forces a preceding one. Moreover in the aligned sector
the folded total two forces a pair (1,1), and otherwise the second
cell is zero. The head determines the sector and is retained for n>=4.
This proves the conjugacy on the image. From the folded root count a
terminal one exactly at odd times when the final total is two.
From the folded all-one state use even times instead.

## 2. First contact excludes every other tail size

A forward step fails if and only if the isolated sweep of the first l
cells ends with carry one and the k-cell tail is not concentrated in
its first cell. With carry one the actual boundary gate pulls only
that cell while the folded gate pulls everything. A zero or pushing
carry gives identical prefix updates.

Start at O_n. Write d for the first positive terminal-one time of O_l.
Until that step the tail evolves independently, so the necessary and
sufficient condition for agreement through d is

    A_k^(d-1) O_k = R_k,      equivalently p_k divides d+k-2.        (2)

The [all-width first-return formula](unimodal-return-kernels.md#an-all-width-canonical-first-return-formula)
gives d=1 for l odd, 2 for l=2 mod 4, 6 for l=4 mod 8,
16 for l=8 mod 16 and 436 for 16 dividing l. For k>=16 the first
sixteen initial ones evolve in isolation through tick 435. Their head
is one initially and two at ticks 1,5,15,435, excluding every such k.
Direct tests on k=2,...,15 in (2) give

| d | Allowed k |
| --- | --- |
| 1 | none |
| 2 or 6 | 2 |
| 16 or 436 | 2, 4 |

In particular a tail of length five or more fails by the 436th
sweep from O_n at every width, regardless of period growth.

## 3. Exact four-cell test

Suppose k=4 and 8 divides l. Start the folded computation at
(1^l,4). Let b be the last cell, necessarily between zero and four,
and let h count the steps since b most recently reached four,
modulo six. Initialize h=0. Increment it only on a 4 to 4
transition and reset to zero otherwise. The following tests use the
values **before** the step.

* The first failure is exactly the first transition 3 to 0 or a
  transition 4 to 0 with h unequal to three.
* Until failure the original terminal bit is [b=4 and h=0].
* If a whole folded lap succeeds then its period equals p_n. Sum the
  terminal readings modulo two for epsilon.

Here is the proof. In aligned phases, while no failure has occurred,
the only possible actual tails are

    b=0     0000,
    b=2     1100,
    b=4     A_4^h O_4,   h even.

Use two sweeps at a time. The first isolated prefix carry c is even,
by propagation through complete good pairs. If c=0, the prefix now
ends in zero and the next carry is zero or one. If c>=2, the prefix
ends in c-1 and the next carry is positive. Indeed the staggered
prefix up to the cell just before this one supplies an even carry,
and its last gate either leaves c-1 or increases it by one. Thus
the possibilities are two idle boundaries, idle followed by pull,
push followed by pull, or two pushes.

Two idle steps preserve the list, since A^2 fixes 1100. A pull after
an idle step sees either the empty tail, 2000, or A_4^(h+1) O_4.
Only the last case can fail, and it succeeds exactly at h+1=3 mod 6
since O_4 reaches R_4 after three ticks and has period six. A successful
pull leaves an empty tail. A push can start only at b=0 or 2.
It produces respectively 1000 or 1110. The next pull works only in
the former case, and the two-push alternatives finish at 1100 and
1111. This proves the claimed list by induction. All the intermediate
tails have terminal zero except for the phase-zero visit to O_4 in
the six-cycle, giving the readout.

If no failure intervenes before the first folded return, this interval
contains the folded root. Indeed it expands to (1^l,4) in n-1 sweeps.
The folded root has only one preimage in the full domain. From that
preimage the ordinary root expansion folds correctly all the way to
O_n, which is exactly n-1 ticks later. For clarity, in the folded
orbit the head first reaches one at step n-1 from the folded root,
so the interval includes this entire final expansion. Thus the
successful return is also the first full return. This proof avoids
assuming that the initial folded all-one state has a unique lift.

## 4. Checks

Run `python -m unittest test_terminal_fold`. The
[code](terminal_fold.py) checks (1) at all cuts through n=9,
the sector decoder through n=12, the finite controls of (2), and
the timing and visit count against literal comparisons.

The following gives the first failed step from O_n with k=4.
A successful entry shows the full period instead.

| n | Result |
| --- | ---: |
| 12 | succeeds, 34 |
| 20 | succeeds, 470 |
| 28 | 478 |
| 36 | 9310 |
| 44 | 1936 |
| 52 | 1778 |
| 60 | 2429824 |
| 68 | 366776 |
| 76 | 366790 |

These are separate finite facts. The audit costs O(n t) gates for a
tested interval of t steps. Whether any other four-cell folds work
for the whole canonical lap remains open.
