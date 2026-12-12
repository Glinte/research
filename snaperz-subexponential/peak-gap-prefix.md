# The six kernel suspensions in marker coordinates

For a row x in the [stopped root basin](peak-gap-stopped.md) let
rho(x) be the number of initial ones in its normalized
[binary marker code](peak-gap-code.md). Equivalently, the last
rho(x) steps of P before reaching the packed root are consecutive
falls of the last occupied site. Let b(x) be that zero-based site.

For a positive integer r let I_r be the union of ordinary cycles
meeting the section with head at least r+1 followed by r zeros.
At every width n>r and every
[unimodal kernel](unimodal-return-kernels.md)

    r in {1,2,3,4,8,16}

one has the exact identity

    x in I_r  iff  rho(x)>=r                     when b(x)>=r.     (1)

The only rows in I_r with b<r are the 2r-1 phases around the packed
root at offsets -(r-1) through r-1. Thus on the **canonical cycle**
all but that interval belong to a single stopped subtree, the one
rooted at I^r R_n where I denotes the inverse sweep. On any other
basin cycle, every phase lies in that subtree or none does.

For an erodible row of width n>r one also has

    x in I_r  iff  the final r erasure ticks are all deletions.    (2)

There are no ramp exceptions in (2). Both tests can use supplied
codes. Computing the codes by literal erosion can be expensive.
The [bounded prefix recognizer](section-prefix-recognizer.md) is
already available for testing I_16 in occupancy coordinates.

## A positive marker on the ordinary trajectory

The stopped marker always sits on a positive site in the ordinary
row at the same time. This holds initially. A pull into the
preceding site leaves that site positive. Otherwise the occupied
site retains a positive effective occupancy, hence a positive
output. Its earlier prefix follows the binary marker rules.

Suppose the final r moves are falls. Just before these moves the
marker is at r and its earlier prefix is the decoding of r ones,
namely U_r obtained from empty by r iterations of y -> I(y||1).
At each drop the final gate of this prefix has effective occupancy
one, pulling in the entire marked pile. This leaves an additional
zero behind the pile. At the end the ordinary head has increased
from the marked size by r and is followed by r zeros. This proves
the implication to membership for **every** r.

For the converse, work between section starts for a kernel r.
Each time the ordinary gate from r-1 to r pulls a **positive**
site r, it begins r consecutive pulls toward the head. This
follows directly from the kernel decomposition. During head
expansion the first singleton arriving at r-1 sees a zero to
its right. Later injections push through the occupied prefix.
Then O_r, the all-one prefix, evolves in isolation up to its
first terminal return. At that return the positive site r is
pulled and the certified r-1 falls follow. They leave site r
zero and complete the section return.

A marker starting at or beyond r and converging to zero must
cross from r to r-1, and its site at that crossing is positive.
Thus its last r steps are precisely those consecutive pulls.
This proves (1).

If the entire mass is at sites below r, the phase cannot be in
the autonomous part with prefix mass r<n. In the initial ramp
before the first site-r activation it must be expanding from a
packed root, since the remote tail evolves autonomously and has
zero mass. In the collapsing part it must likewise collapse to
that root. The root ramps have last site exactly the absolute
offset up through r, proving the exception count.

For (2) use the ordinary eraser with marker starting just beyond
the last site. Its earlier prefix stays balanced by
[prefix coupling](eroding-prefix-invariant.md). At site r its
earlier prefix is balanced and site r is positive by the Catalan
bound. If x is in I_r the kernel's pull then gives the r final deletions.
Conversely those deletions start from U_r before a positive site
r, hence yield the section in x itself. This direct argument for
(2) needs no finite recognizer.

## Exactly which all-one code prefixes persist under extension?

For an admissible earlier prefix u use C(u) for its normalized
code. Consider the implication

    C(u) starts with r ones  =>  C(u||a) starts with r ones     (3)

for all such u and every positive integer a.

For a kernel r, complete u||a with one extra positive site and
trailing zeros. This is a basin row. Start two markers on this
ordinary trajectory, one at the site carrying a and one at the
extra site. The first marker follows C(u) and proves section
membership by the forward implication of (1). The second follows
C(u||a) and proves (3) by the converse.

Conversely, test (3) just on u=U_r and a=2. The first r marker
steps on U_r||2 put the entire pile at the head, leaving r
zeros. Indeed the marker after that pile stays put, since the
pile is pulled from the last cell and that cell remains zero.
The word is now (r+2,0^r). The next r sweeps expand the packed
head and drop the final site on the last tick, leaving (2,1^(r-1)).
One nonshortening step leaves O_r, also at r=1. Hence (3) forces
the last r erasure ticks of O_r to be consecutive deletions.
There are only r deletions in total. Thus the first terminal
return of O_r starts exactly those drops. In a row O_r||1 this
means the last site falls r times consecutively at that contact,
precisely the unimodal kernel test. Its
[all-width classification](unimodal-return-kernels.md) proves
that (3) holds exactly at the six listed values.
