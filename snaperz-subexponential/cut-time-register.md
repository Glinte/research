# Remove four particles with one moving level

For n=k+4 even, k>=2, let u run over **all native width-k rows**.
At the last occupied site b(u) add two particles, then add a single
particle at each of b(u)+1,b(u)+2 and pad by zeros. Write X(u) for
this width-n row. In particular X(R_k)=A² R_n.

The first positive return to this section is one walk on the
[width-k+2 release graph](cut-time-threshold.md) with one integer
register. Along a segment of that graph the register can pass
unchanged above the highest crest. At most **two other integer
inputs** pass through the whole segment. Every crossed edge costs
exactly its original lower duration, independent of the register.

The [algorithm](cut_time_register.py) computes the section map,
period, terminal count and far centre. It contracts the
[three-port chains](cut-time-ports.md) and their intervening
level matchings. The [general two-rank rule](peak-gap-two-ranks.md)
uses an analogous contraction with only two ports. A bound on
the total length of the lower walks is still missing.

## The matching

Let K be the contact reflection in width k. Let B(u) be the label
of the next section row after X(Ku). This is an involution, since
A^4 K_n reverses time and acts by K on the section. Indeed X(u)
is a k+2 release with left row pile(u,b(u)). Its J edge acts by
K on u, by the [crossing product formula](cut-time-pair-path.md#two-involutions).

Use the lower I,J graph on E_k. Write u=A^l x uniquely with x
post-U and 0<=l<=d(x), i.e. trace back the terminal D run. Start
at x, and set r=b(u)-1 for l>0. For l=0 start with the extra
symbol O, which can occur only on entry or exit.

1. Move to v=J x. Put H=H(v). If r is an integer less than H,
   exit with B(u)=A^(r-b(v)+1) v.
2. Otherwise cross the lower I edge to z=I v. Put L=L(sigma v).
   An integer r>=H+2 stays unchanged. On the other three symbols
   the rule is

       (O,H,H+1) indexed by i=0,1,2
       i -> (L-2-i) mod 3.

3. For an O output exit with B(u)=J z. For an integer output
   use it as r and set x=z, returning to step 1.

An integer at step 1 satisfies b(x)<=r. At any fixed edge of
the expanded matching stop immediately with B(u)=u. These are
exactly the following cases.

* At step 1, an integer r and J x=x.
* At step 2, I v=v and the register symbol does not change.

The two uses of J with symbol O merely translate the labels,
so a fixed J there does not count.

A segment of successive lower I crossings has a short description
for its through paths with integer input and output. Let M be the
largest H there. Above M+1 all levels pass unchanged. The maps
on continuing levels are partial injections. Levels <=M+1 stay
<=M+1, and at any crest of height M only M and M+1 can continue
as integers in this range. There are thus at most two additional
input-output pairs regardless of the length or heights in the
segment. This does not locate the first exit for a failing input.

## Why this follows the physical section

Use the graph on E_(k+2) in sigma coordinates. The original
crossing vertex for X(Ku) becomes

    tau(u)=sigma pile(Ku,b(u)).

For l>0 this equals C(x,b(u)-1), since pile(Ku,b(u)) is
C(x,b(u)). For l=0 it equals O(Jx) in the port notation.
Consequently the section labels comprise exactly the columns
below H and the O ports. The edge P between section labels acts
as K. The packed label is R_k.

On a column C(x,r) the Q edge follows the lower graph starting
with J, passing any I edge with H<=r-2, and stopping at H>=r-1.
This is the [height restriction](cut-time-threshold.md#restricted-matching).
On stopping, the column lies either below H, at H, or at H+1.
Below H it is a new section label. In the other two cases it
is a port with index 1 or 2. Now use the port pairing, including
the identification at L=1. The opposite port either exits to an
O label or continues through another column Q edge. Starting from
an O label uses that same pairing immediately. This proves the
walk and its fixed-edge rules. Finiteness of the original path
between section vertices follows from the permutation first
return. The graph description skips exactly its intervening
vertices, so this is a first return even for a nonpacked input.

## Duration and terminal visits

Compute charges t and v once along the walk. An endpoint label
u=A^l x contributes l+1 to t and zero to v. Include the other
endpoint B(u) on exit, unless stopping early at a fixed edge.

For an I crossing let d_0=H-b(v), d_1=H-b(z), and put

    g = 2+d_0+d_1+2L.

The duration charge is g. For an unchanged high level r>=H+2
the visit charge is g if r=k and zero otherwise. For a port
crossing i to j the visit charge is zero unless H=k-1. At that
height it is

    2 floor((L+1-i)/3) + [i=2](d_0+2) + [j=2](d_1+2).

Halve both charges on a fixed I crossing with unchanged register.
There is no J cost. The ordinary first return X(Ku) to X(B(u))
has actual duration t and visits v/2 for B(u) different from u.
For B(u)=u the duration is 2t and the visits are v.

To check the accounting, use W from the restricted walk at the
upper width. Each column C(x,r) has preimage under sigma with no
initial D when r<=H(x). At H(x)+1 allow one initial D and charge
the remaining 1+d(z) separately at O(z) if the ports coincide,
where z=I x. This agrees with the isolated-row charge at an O
port when the ports are distinct. Distribute the Q half-lengths
at the two ends of a column pair by
[equation (3)](cut-time-threshold.md#restricted-matching).
The resulting endpoint charge at a column is

    r-b(x)+2+[r=H(x)+1],

and the passed lower I edges contribute g each. At a terminal
column r=k the corresponding visit charges are r-b(x)+1 and g.

For r<H(x) the endpoint charge is exactly l+1. At ports 1 and
2 it is d+2 and d+4 respectively. For port 0 take d from its
1+d bonus, leaving one for the section endpoint l=0. Thus the
port charges at index i are d+2i. Adding the two charges and the
isolated rows of their chain gives

    d_0 + d_1 + 2i + 2j + 6 floor((L+1-i)/3) = g,

using j=(L-2-i) mod 3. This also accounts for the zero-length
identifications. The visit formula counts the isolated rows and
the two possible terminal columns. At a fixed edge take each
distinct term once by reversal. Over the physical section path,
a nonfixed matched pair of upper vertices pays the whole motion
duration plus two J steps, and twice its physical visits. The
fixed-path reversal doubles the time and restores the stated
visit count.

## Packed path and centre

Start at R_k and alternate B and K. Stop at the next fixed edge.
The period is twice the accumulated t and the terminal count is
the accumulated v. A fixed K at u gives A^(-2) X(u) as the far
centre. A fixed port crossing uses the
[port centre rule](cut-time-ports.md#charges-and-centres).

For a fixed lower edge inside a column Q walk, the ordinary
width-(k+2) centre is the lower crossing or motion centre from
[the threshold recursion](cut-time-threshold.md#constructing-the-actual-far-centre).
Apply the motion centre rule once more with peak r+1. To obtain
the half length needed there, start at r-b(x)+1 on entering the
column, add g per passed lower edge, and add g/2 if the fixed
edge is I. This is precisely the midpoint formula for that Q
walk. The only necessary information about this sum is its parity.

Run `python -m unittest test_cut_time_register`. These tests check
actual first returns, both orientations, clocks and fixed midpoints
over all native inputs through k=12, and packed periods, visits
and far centres through n=36. For instance n=36 has period 37586
and uses 314 B matches along the packed path. Lower walks and
their recursive queries are additional work.
