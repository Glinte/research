# Two ports at each one-particle arc

In the [arbitrary-width reflection graph](peak-gap-graph.md), every
maximal interval with a free last particle can be contracted by the
length modulo two of a lower arc. In particular every nontrivial
lower arc contributes exactly two entrances, including its endpoint
conventions. This complements the [modulo-three contraction](cut-time-ports.md)
for lifting a native pair. All clocks and actual centres are retained.

Use the notation of the one-particle graph. We work in R_(m+1),
so its packed path counts width m+2. Lower vertices x are in R_m.
Put h=H(x), s=Sx, ell=ell_x and z=I x. Thus H(z)=h and
Q s=S z. S is the ordinary return on vertices. Write K for
contact reflection.

## The free rows

A free vertex is a post-F row. In R_(m+1) it is pile(v,r), with
b(v)<=r-2. Follow the width-m orbit of v. If it never reaches r-1,
all the rows on this orbit, and its K-reflection, stay free after
placing the extra particle at r. Here S acts by A on the core, and
J=Q by K. Thus JI acts by A² on the core. This part is disjoint from
the post-U vertices and cannot contain the packed root.

Otherwise the preceding and following visits to r-1 delimit one
unique U ... D arc. With h=r-1 and s its post-U row, this identifies
x=S^(-1)s. The free list from that arc is exactly

    F(x,k) = pile(A^k s, h+1),           0 <= k <= ell-2.         (1)

Here ell>=2. Its reflected list is indexed by z. In fact

    J F(x,k) = Q F(x,k) = F(z,ell-2-k)

since K S z = mu(s) = A^(ell-2) s. Every free row outside the
disjoint components above occurs on one such list.

## The matching

For each x with ell>=2 define two ports in the **original** I,J
coordinates. The first edge enters the chain at that port.

| i | Vertex | First edge |
|---|---|---|
| 0 | B(x)=C(Jx,b(x)) | I |
| 1 | E(x)=pile(K Sx,h+1) | J |

The chain crosses exactly ell-1 edges and reaches the port

    (z, j),             j = (ell-i) mod 2.                       (2)

The claim includes a fixed edge when x=z and i=j. As usual the
path turns back there, so following it to the fixed edge suffices.

To prove this, define v(x,0)=B(x), and for 1<=t<=ell-1 take
v(x,t)=F(x,t-1). Then v(x,ell-1)=E(z). The first S step sends
B(x) to F(x,0). Indeed the last particle takes D once, releasing
at the smaller row x, and then advances d(x) more times. The lower
U opening at h leaves the final particle at h+1. The next steps
along the free list also advance one index. By Q=J on free rows
we have

    I v(x,t) = v(z,ell-2-t)          for 0<=t<=ell-2,
    J v(x,t) = v(z,ell-t)            for 1<=t<=ell-1.

Two successive steps I then J increment t by two where both apply.
This proves (2), also when starting with J at E(x).

The [algorithm](peak_gap_ports.py) detects entry at B by final
gap zero and a next D, requiring a lower U opening. Entry at E
has gap two and the lower core is about to take D. In the first
case reflect the core and apply J to get x, and in the second
reflect the core and apply the inverse of S. These are inverse
to the displayed port formulas. Indeed a tied final particle
takes D exactly when the core proposes D or F, and thus the
reflected core is a vertex.

## Charges and the fixed edge

Put a=floor((ell-i)/2). There are a I edges counting the entire
chain, each with a single F as the upper arc. In the weight
convention (3) of the one-particle graph their total charges are

    W = 4a + 2(1+d(x))[i=0] + 2(1+d(z))[j=0],
    V = 2a [h=m-1].

This follows by paying two per endpoint, plus twice the initial
advance run. Only a B endpoint has advances, exactly 1+d at that
end. The common upper peak is h+1. Therefore the chain can be
contracted whole in a restricted walk whenever h+1 is below its
wall. In the packed walk there is no wall.

If x=z and i=j use half these charges. In this case ell is even.
Let u be the midpoint of the fixed lower Q arc, fixed by K. Put
y=pile(u,h+1). For a odd the middle edge is I. Its Q vertex is y,
because the middle free index in (1) is ell/2-1. Thus the centre
in width m+2 is pile(A^(-1)y,h+2) by the single-F rule. For a
even the middle edge is J, fixed at y in the original coordinates.
Its centre is A^(-1) L(y). These cases include ell=2 with a
one-edge chain.

Run `python -m unittest peak_gap_ports_test` to check both
directions of every chain, restricted walks at every allowed wall
through width eight, and packed periods, visits and centres through
width thirty against the uncontracted matching. For example at
width 34 a fresh PortGraph uses 1590 edge or chain queries and
1059 cached arc answers, versus 3528 edge queries and 3528 arc
answers in a fresh Graph. The extra coordinate computations may
cost more than the saved edges. No subexponential bound on the
remaining contacts is known.
