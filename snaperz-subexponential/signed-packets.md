# Odd primitive periods on a period-four background

For every k>=0 there are two explicit families with a permanently empty
last cell. A single added or removed unit on the [period-four delay
family](delay-cell-families.md) gives these parameters.

| Change | Width | Mass | Primitive period |
| --- | ---: | ---: | ---: |
| +1 and append a zero | k+6 | 7+2k | 4k+13 |
| -1 | k+5 | 5+2k | 4k+7 |

In particular every odd period from eleven on occurs on a word of
**mass greater than width** with a permanently empty last cell.
Every coordinate at arbitrary binary time is given by constant
many arithmetic operations. A finite supplement gives such a word
fixed by d sweeps for every d>=4. This will give a nonrationality
test for fixed-period counts. These words are auxiliary blocks.
Appending their excess in zeros gives Catalan states on silent cycles.

## Background and outgoing motion

Use zero-based indices. Let B(t) have the following parts in order.
All phase indices in this proof are taken modulo four.

* Two entries (4-s, 3[s>0]) at phase s=t mod 4.
* k entries indexed by j=0,...,k-1, with value (2,0,3,3) at
  index t-j in this four-term list.
* The three-cell word Q at phase t-k, with successive values
  200, 000, 100, 110.

By the [delay identity](delay-cell-families.md#2-closing-the-signal-with-a-head-and-a-receiver)
or four direct gate checks, A B(t)=B(t+1). The mass is 6+2k.
Write e_i for a unit at position i. Start at B(0)+a e_0,
a=1 or -1. In the positive case append a zero and omit it in all
formulas below. It stays zero since the preceding cell never exceeds
one.

For 1<=t<=k+2 the trajectory equals

    B(t-a)[:j] || B(t)[j:],      j=t+[a<0].                    (1)

At negative sign the same formula also holds at t=0. At positive
sign the first sweep of the head five gives the formula at t=1.

Here are the local splice checks for continuing (1). The inputs
are the effective left value l at position j-1 after the earlier
gates, then the two entries of B(t) at j,j+1. The outputs are
after the next two gates.

| Sign | Cut j | Inputs | Outputs |
| --- | --- | --- | --- |
| + | 1 through k+1 | 4,3,0 | 3,3,1 |
| - | 1 through k+1 | l,0,2 | l-1,3,0 |
| - | k+2 | l,0,0 | l-1,1,0 |

In the last two rows l=4 at j=2 and 3 elsewhere. To check the
effective values in the middle cells, a delay cell receives flux
(-2,1,1,0) in its own phase order. Its effective values are
therefore (0,1,4,3). The first two head cells use the head
formula above. The first two outputs in each row are the entries
of B(t+1-a) at j-1,j. The third is the ordinary effective value
of B(t) at j+1. Hence the rest of the sweep agrees with B(t+1)
and the splice advances by one.

## Reflection at the right and return

At time t=k+2 the positive state is B(t-1)+e_(k+2) and the
negative state is B(t+1)-e_(k+3). Thereafter each state is
B(t-a)+a e_i until the return. The right-end checks below give
the position i relative to the beginning k+2 of Q.

| Sign | t-k | Relative position |
| --- | --- | --- |
| + | 2,3,4,5,6,7,8,9 | 0,1,2,2,2,2,1,0 |
| - | 2,3 | 1,0 |

Indeed the actual Q words in the positive row are
100, 110, 111, 201, 001, 101, 120, 300. For the negative row
they are 100, 100. The incoming flux to Q is again
(-2,1,1,0) in Q phase order. At phase zero a pull into the
previous cell will transfer the perturbation, so only the last
entry of each row uses that phase with its head changed.

Put b=k+9 for a=1 and b=k+3 for a=-1. At t=b the modified site
is k+2 at Q phase zero. The cell just to the left pulls it to
position k+1 in one sweep. For each i=k+1,...,1 the perturbation
now spends three ticks at i, then moves left one site. For a
delay cell those phases are 2,3,0, with the receiving sweep
having set the first of them. At phases 2 and 3 its effective
value is 4 or 3 before perturbation, so either sign preserves
the push and keeps the difference. At phase zero it is pulled
by its left neighbor. At site one the phases are 1,2,3 of
the head pair, with the same two pushes followed by a pull.
This proves the return at b+1+3(k+1), exactly the stated period.
The pull from site one is the unique reset of the head to 4+a.
Every other head reset is to four. This proves primitivity.

## All durations

For d divisible by four use 13110. Otherwise reduce an even d to
its odd half. For odd values 3,5,7,9 use respectively the words

    1132010, 141210, 1141100, 1341100.

The first is used only for the original d=6. Their direct sweep
periods are 6,5,7,9, respectively. Their terminal cells remain
zero and their mass exceeds width. For every larger odd value
use the indicated signed family according to its residue modulo
four. In the negative case k>=1, so the excess is positive.

Run `python -m unittest test_signed_packets`. The [implementation](signed_packets.py)
is checked at every phase for k from 0 to 40, by literal sweeps
of all witnesses through d=200, and at selected coordinates with
k=10^200.
