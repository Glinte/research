# Exactly nine amplitudes reach the minimum silent receiver width

Feed a nonnegative block the periodic input (-d,1^d,0). At each tick
add the current input to the head and apply A on the whole block.
Require the head to be d just before the negative input. A receiver
is silent if its last cell stays zero, and here it must return after
one input period.

**Theorem.** A silent receiver needs at least d+1 cells. At width
d+1 a solution exists exactly for 1<=d<=9. For each of these nine
amplitudes it is unique when anchored at the negative input.

This classifies the sharp-width case of the
[delay-cell insertion law](delay-cell-families.md). In particular
the amplitude-nine receiver at phase zero is

    (9,0,2,0,5,0,3,0,1,0).

It gives a silent **primitive eleven-cycle** at every width w>=12
of mass 9w-77. At width 18 this is 85, four above floor(w^2/4)
and seven above the mass of the earlier amplitude-seven construction.
Indeed insert w-12 delay cells after the two-cell head. Their added
mass is 9(w-12), the head and receiver contribute 11+20, and the
first coordinate visits 11,10,...,1. The
[constructor](frontier_receiver.py) reuses the delay family's phase
arithmetic, including at binary-encoded widths.

This concerns periodic driven blocks. Larger receiver widths and
returns after several input periods are separate questions. The
complete cycles obtained by the insertion law are foreign to the
canonical root, as explained in the delay-cell result.

## 1. A charged state and two reductions

Allow q>=1 idle ticks, so the input is (-c,1^c,0^q). Write Q for
the state before the negative input and R for the state after the c
unit inputs. The [terminal-cap theorem](terminal-cap-maximum.md)
gives x_i<=w-1-i at every phase, with zero-based cells. The input
has net zero and every letter is at most one, as required there.
In particular Q_0=c forces w>=c+1.

Take w=c+1. Write Q=(c,I y) with I the inverse sweep. The state
immediately after the negative input is (0,y). Hence

    R=J^c(0,y),            Q=A^q R,           J(v)=A(v+e_0).     (1)

Here e_0 adds one unit at the head. For a suffix z=(z_0,z') the
first injection gives (1+z_0,0,A z'). Every further injection
preserves the positive first value and injects on the tail. Thus
R has c positive cells and a final zero. Moreover R_i=1 at every
even i<c. Indeed the next ordinary sweep must leave the last cell
zero. At the first cell of the positive run a value above one would
push a unit through the rest of the run and into that zero. A one
pulls its neighbour and clears it, leaving the same test two cells
farther right. This includes a final unpaired positive site.

For q=1 or 3 and c>q+1, the prefix of R is forced to be

    R = 1^q || (c-q) || Z.                                   (2)

For q=1 the head after A is 1+R_1=c. For q=3 write the first four
entries as (1,a,1,b). The first two sweeps give

    (a+1,0,b+1,0),       (a,b+2,0,0).

If a>=2 the next head a-1 is below c by the staircase bound.
Thus a=1 and b+3=c. In both cases the displayed prefix evolves
independently through q sweeps, ending at (c,0^q).

**Reduction.** The suffix of width c-q is a silent receiver for

    c' = c-q-1,               q' = 2q+1.                    (3)

To check the phase shift, let W=A^q Z. After the q ordinary sweeps
the state is (c,0^q,W). The negative input gives (0^(q+1),A W).
The first q unit inputs convert the prefix to (1^q,0) and the
suffix to A^(q+1) W. The next unit passes through the ones and
pulls the head of the suffix. This demand must extract c' units
because the resulting prefix is (1^q,c-q) and all remaining unit
inputs preserve that prefix. They inject once each into the suffix,
a total of c' times. The suffix has therefore had q+1 ordinary
sweeps in addition to the earlier q, one negative input demanding
exactly c', and c' unit inputs. Each suffix phase is a suffix of a
silent phase of the original receiver. This proves (3), with no
assumption about smaller-width periods.

Starting from d>=14, the two reductions give (d-2,3) and then
(d-6,7), the latter with c=d-6>=8.

## 2. Seven idle ticks are impossible at the lower bound for c>=8

Suppose such a receiver exists. Write the first eight cells of R as

    (1,a,1,b,1,h,1,k).

The first two ordinary sweeps give the prefix

    (a,b+2,0,0,h,k+2,0,0).

After the third sweep the fifth cell has some value u>=1. The
first five cells are

    (b+3,0,0,0,u)                 if a=1,
    (a-1,b+2,1,0,u)               if a>1.

If a=1 and b>=2 the head loses four, ending below c. If a=b=1
the head goes 4,3,2,1,2. Neither case can finish at c>=8.

For a>1 put g=a-1. If g>=5 the head again loses four. For
1<=g<=4 it resets to b+3 after g ticks, since the second value
b+2 is preserved while the head exceeds one. It then loses 4-g
units. Since b<=c-3, reaching c requires g=4 and b=c-3. During
the three ticks with head above one the initial 1 at site two
stays there. The zero at site three becomes 1+u on the first
tick and stays unchanged. The last reset therefore leaves

    (A^7 R)_2 = 2+u >= 3.                                   (4)

Compute the same coordinate from the injections in (1). We have
R starting (1,5,1). Its first entry forces y=(0,v). Put t=A v.
After the first injection the state is (1,0,t). Thus R_1=5
forces t_0=4, and R_2=1 forces A(t[1:]) to have head zero,
equivalently t_1=0. Consequently v=I t begins (1,3), and I v
begins with two. But Q=(c,I y)=(c,0,I v) now has Q_2=2,
contradicting (4).

## 3. Finite cases and replay

At 1<=d<=13 take q=1 and enumerate the charged rows R. Set R_d=0,
all even sites before d to one and, for d>=2, R_1=d-1. At every
remaining odd i use 1,...,d-i. For each row apply one ordinary
sweep, check the demanded head, then subtract d, sweep, and perform
d injections. Require silence at every phase and equality with R at
the end. By (1) this is exhaustive and each accepted row determines
exactly one Q.

| d | Q |
| --- | --- |
| 1 | (1,0) |
| 2 | (2,0,0) |
| 3 | (3,0,1,0) |
| 4 | (4,0,2,0,0) |
| 5 | (5,0,2,0,1,0) |
| 6 | (6,0,2,0,2,0,0) |
| 7 | (7,0,2,0,3,0,1,0) |
| 8 | (8,0,2,0,4,0,2,0,0) |
| 9 | (9,0,2,0,5,0,3,0,1,0) |
| 10 through 13 | none |

Run `python -m unittest test_frontier_receiver`. There is an
independent check enumerating the entire staircase of possible Q
through c=7 at q=1,3,7, a replay of the finite cases, and literal
full eleven-cycle checks through 40 inserted cells.
