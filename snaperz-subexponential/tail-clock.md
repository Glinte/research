# Testing the next possible terminal clock after the minimum

Let y=u||O_L with u Catalan of width m, O_L a string of L ones, and
L>=2. The run need not be maximal. Write q for the first **positive**
time that I=A^(-1) takes y to a word ending in one. This is a return
on the terminal section. For L=1 and u ending in zero, q=1.

Here is a second exact clock test. It gives the first endpoint as well
as the time in the success case, and an explicit delay bound otherwise.
For a fixed prefix it can sometimes decide all sufficiently large L by
one computation. It does not bound the number or duration of the other
returns on the canonical orbit.

## The inverse accounting identity

In [last-prime coordinates](prime-slices.md) write a nonterminal word
as x||P(v), with v nonempty. Put B(x)=I(x||1), w=I(v), and let r be
the number of trailing ones of x. The previous factors are

    (B(x), w[1:])                         if w begins with one,
    (I(x[:|x|-r]), O_r||w)               otherwise.

This inverts the cut transfers. In the first case w[1:] is Catalan.
In the second, w starts with v_0+1. Define

    Phi(v) = 2|v|-v_0,      Phi(empty) = 0.

Each tick decreases Phi by one except for an extra **increase**
of 2r+v_0 in the second case when r>0. Indeed in the first case with
|v|>1 the head of w[1:] is v_0-1. Thus the time to the next terminal
visit is exactly the initial Phi plus the sum of all the extra terms.
This is the inverse version of the [forward gap identity](slice-clock.md).
In particular no later event can cancel an extra term.

## A bounded collapse followed by a walk

Perform L-1 steps of [reverse erasure](reverse-erasure.md) on u. Before
each inverse sweep, strip **all** trailing ones at zero time. Record
their stripping times 0<=t_1<=...<=t_a<=L-2. The empty word stays
empty. Do not strip again at time L-1. Call the word then remaining x.
With t_0=0 put

    S = t_a,   G = L-S,    d = (t_a-t_(a-1),...,t_1-t_0),
    b = (1+d_1,...,1+d_a) || 0^S,    M = a+S.

Use d empty and S=0 when a=0. Then G>=2, b is Catalan of width M,
and the exact state at time L-1 is

    x || (G) || b || 0^(G-1).                              (1)

No earlier positive time is terminal. To see this, at step j<=L-1 the
first m+1 cells undergo the [driven sweep](forced-clock-latch.md)
K(z)=I(z+e_last), with the rest of the tail becoming O_(L-1-j)||0^j.
This follows by sweeping the tail right to left, using the positive
last cell of the driven part. Its value starts at one, increases by
one per step and freezes on each strip, with a new one immediately
to its left taking over. This gives (1), including zero gaps.

In (1) the right factor v equals (G-1)||b||0^(G-2). The elapsed
time plus Phi(v) is

    T = 2L + 2a + S - 2.                                  (2)

To decide whether q=T generate a walk of 2M steps from b as follows.

* H when b begins with a positive entry. Replace b by I(b)-e_0.
* U when b begins with zero. Replace b by I(b[1:]).

Stop at the empty word. H decreases mass by one, U decreases width by
one. Every suffix always has mass at most its width. This holds under
inverse gates because the only branch increasing mass to the right of
a gate is (a,0) -> (1,a-1), which uses the bound one cell farther left.
Thus the drift e=#H-#U, equal to remaining width minus mass, stays
nonnegative, and ends at zero. There are exactly M steps of each type.

Start h=G-1 and use the following actions on x alongside the walk.

* On U take x <- B(x) and decrease h by one.
* On H with x empty or ending in zero take x <- I(x) and increase h
  by one.
* On H with x ending in r>=1 ones, **stop**. The first extra term
  gives the bound

      q >= T + 2r + h = 3L + 2a - 1 + e + 2(r-1),         (3)

  with e taken just before this step.

Indeed until this stop the right factor is always (h)||b||0^(G-2),
where h=G-1+e. Its inverse sweep on a positive b head pulls one into
h, giving H. On a zero head it leaves one and passes h-1 forward,
giving U. In the latter case e>=1, so h>=2. This proves the claimed
walk and bound. If it finishes, the right factor is R_(G-1). The
last G-1 actions are all U. Hence **q=T** and the terminal endpoint
is B^(G-1)(x)||1 with x taken at the end of the walk.

The [algorithm](tail_clock.py) takes O((m+L)^2) operations on integers
of O(log(m+L+2)) bits. With no strips it gives the old minimum
2L-2. The extra cost of a failed test beyond its prediction T is
at least G+1.

## One certificate for every long tail

Suppose u is erodible, and let s=w(u) be the number of inverse sweeps
in its complete reverse erasure. For every L>=s+2 the collapse removes
a=m cells, S=s, and the walk starts with x empty. The same b and
actions on x work simultaneously for all these lengths. Thus either

* q=2L+2m+s-2 throughout the range, or
* q>=3L+2m-1+e+2(r-1) throughout the range, using the first failure.

Constructing the certificate costs O((m+s)^2) coordinate operations.
The possibly large s is charged. After construction, evaluating the
clock or bound uses only additions and small integer multiples.
For example u=(2,0)^k with k>=1 gives s=1 and q=2L+4k-1. Indeed
I(u)=O_m, giving b=O_(m-1)||(2,0). After i steps for 1<=i<=m
the remaining b is O_(m-i)||0^i||1. Hence the actions are
H^m U^m H U. The first m actions keep x empty and B toggles the
terminal bit on Catalan words, starting with B(empty)=(1).
Since m is even, the last H succeeds. This extends the earlier
[two-copy rule](scalar-clock-congruence.md). For u=(5,1,0,0,0,0) the certificate gives s=10 and
q=2L+20 for every L>=12. For u=R_2||R_3 it gives s=7 and fails the
equality test for every L>=9.

There is an exact state formula even when the test stops. Complete
the walk, replacing **every** failed H by

    x <- I(x+e_last).

Call the final word X and the number of failures D. Then |X|=M=m+s
and its mass is M+D. If L>=s+D+2, the state at time L-1+2M is

    X || (G-D) || 0^(G-1).

Indeed (1) keeps its form with the large entry now G+e-f after f
failures. An H gives that entry one unit from b. It passes one to
the left when x ends positively. A U shifts the large entry one
place right, decreases it by one, and appends a one to x before
sweeping. The entry stays at least two by the hypothesis. After
another g=G-D-1 inverse sweeps the physical state is

    B^g(X) || 1 || 0^D    at time 2L+2m+s-D-2.            (4)

No earlier positive terminal visit occurred. In fact the last G-1
zeros persist during the walk, and the growing left word advances
only one cell per step thereafter. For D>0 formula (4) leaves a
new waiting problem.

## Replay

Run `python -m unittest test_tail_clock` for all choices of u and L
through total width eleven, tests of the inverse identity and walks,
long-tail certificates, the surplus formula and the three saved
width-50 exceptions. The command `python tail_clock.py 16 24 31 35 40 50 69`
independently replays every gap from O_n, with maximal L.

| n | q=1 | Minimum L>=2 | Further exact | Unresolved | Ticks in unresolved gaps | Period |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0 | 1 | 0 | 1 | 436 | 466 |
| 24 | 0 | 29 | 28 | 1 | 56 | 942 |
| 31 | 38658 | 6917 | 36 | 215 | 60654 | 115318 |
| 35 | 36734 | 19493 | 12 | 81 | 116251 | 201661 |
| 40 | 0 | 489 | 45 | 74 | 18012 | 21606 |
| 50 | 0 | 71669 | 0 | 3 | 296356 | 439822 |
| 69 | 727243 | 64305 | 0 | 0 | 0 | 1125011 |

The width-50 gaps have lower bounds 28, 66, 66 by (3). Their actual
values are 293552, 1402, 1402. Even at width 69, deciding each gap
individually still requires a large number of section visits.
