# Exact substring counts on the inverse lap

The [local history counter](local-history.md) uses the complexity of
individual occupancy words. The [measurement](local_history_measure.cpp)
independently enumerates the nonroot rows and obtains the exact maxima
for three alphabets at every site. It uses no cyclic substrings.

    g++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/local-history
    /tmp/local-history 50
    /tmp/local-history 69
    /tmp/local-history 224 1000000 27

The third command examines only site 27 in the first million nonroot
rows, or the whole nonroot history if shorter. Omit the site for all
sites. Sites start at zero. The first output line gives the number of
nonroot rows L. A **lap** gives the period L+1. A **cap** gives lower
bounds on the full-word maxima. The program accepts widths 1 through
32768 and stores at most 2^31−2 rows per site with 32-bit indices.
Use a cap that fits available memory for large widths.

## Collision masks and episode lists on a complete lap

    /tmp/local-history --opposite 15
    /tmp/local-history --positive 16
    /tmp/local-history --positive 16 465 6
    /tmp/local-history --singletons 16
    /tmp/local-history --visible 18
    /tmp/local-history --multiple 36
    /tmp/local-history --flux 35
    /tmp/local-history --first-hits 35
    /tmp/local-history --tokens 43
    /tmp/local-history --prediction 43

These modes include the root at tick zero and omit its first return.
The first line reports the period p. The optional cap still counts
nonroot rows, so a cap below \(p-1\) gives an error before any output.
The third command measures only site 6. Counted substrings never wrap.

* At any width, [opposite](rank-clock-opposite.md) reports V for
  the joint word \((M_j(t), M_{j+1}(-t \bmod p))\) at each site j.
* At even widths, [positive](rank-positive.md) reports the sparse
  A marking of \(M_j\) and sole-discharge C marking of \(M_{j+1}\)
  separately at site j. The final A and C lines maximize each
  column. The P line gives \(D_+\), the maximum over both columns.
  At the head the right mask is unmarked. Exterior masks are zero.
* At even widths, `--singletons` measures sites \(1\le j<n\).
  Select occupied runs of j starting with an empty left neighbor.
  Each selected run contributes one letter.
  R is the support of \(j+1\) immediately
  after this run ends. F indicates that the **next** occupied run
  of j has length one. Set r to R if that next run also starts
  with an empty left neighbor, and zero otherwise. Without a next
  run in this lap, F and r are both zero. The R and r columns
  report the ratios for \((F,R)\) and \((F,r)\), respectively.

  B measures \((F^*,r)\). Look at all unselected runs after the
  current selected run and before the next selected run, or through
  the end of the lap if there is no next selected run. Set \(F^*=1\)
  exactly when this list is nonempty and every run in it lasts one
  tick with birth pile one. The program checks that the B word is a
  palindrome after removing its last letter. The ratio includes that
  last letter. Lengths count letters on these lists. An empty list
  gives \(0/1\). The three final lines maximize the columns separately.

### Visible episodes

At even widths `--visible` measures the
[visible-episode criterion](rank-visible.md) at sites \(1\le j<n\).
Let \(A=M_j\) and \(C=M_{j+1}\) be the left and right collision
masks. An episode is an occupied run of j. Call it selected if
the left neighbor is absent at birth, and ordinary otherwise.
It is visible if its length or its birth pile exceeds one.

* **E** reports \(E_v\) on the tick clock. Mark the first A hit
  of a selected episode exactly when its right neighbor was
  present at birth and the preceding episode was ordinary.
  Use the cyclic predecessor for this mark.
* **G** reads one pair \((H,T)\) per visible episode. H records
  any invisible episode after this one and before the next
  visible episode, stopping at the end of the lap without
  wrapping. T is the right support just after this episode's
  final tick, called its drop.
* **D** reads one triple \((b,g,q)\) per visible episode. Here b
  is the length of the final A run, g counts consecutive C hits
  immediately before the drop and q is the pile at the drop
  minus one. When the drop is the only discharge in the episode,
  use \((b,-1,-1)\). A discharge is an occupied tick with C zero.

An empty list has ratio \(0/1\). The final lines maximize the
three columns separately. G and D measure the entire joint
query words, including factors the arithmetic tests handle
directly. At width 18 the respective maxima are \(305/16\) at
site 10, \(40/5\) at site 11 and \(57/4\) at site 10.

### Multiple discharges

At even widths `--multiple` compares four markings of the
same incoming collision mask at each site \(1\le j<n\).
E uses the plain A bits. I adds a flag on the first A hit
if the episode discharges more than once. F uses just the
[ends of short-gap chains](rank-multiple.md#a-choice-requiring-no-marks-on-c).
V uses the visible marking, identical to the E column of
`--visible`. All four are measured on ticks. The chains
use cyclic neighbors and the substrings never wrap.

| Width | E | I | F | V |
|---:|---:|---:|---:|---:|
| 22 | 353/18 | 377/18 | 373/17 | 318/16 |
| 26 | 364/18 | 389/18 | 384/17 | 390/19 |
| 28 | 854/25 | 891/25 | 893/25 | 921/25 |
| 36 | 3857/28 | 3818/27 | 3989/28 | 3702/26 |
| 42 | 68414/36 | 67841/34 | 69199/34 | 68829/35 |
| 50 | 136951/41 | 135705/39 | 134053/38 | 136939/40 |

F has fewer flags but a slightly higher maximum ratio
than I at all six widths. Locating the ends uses information
from neighboring runs. It can distinguish equal substrings
near their boundaries. None of these ratios measures the
additional cost of checking the gaps.

### Marked masks and retained gaps at every width

For either parity and n at least two, `--flux` measures the
[all-width visible bound](rank-flux-visible.md) at sites
\(1\le j<n\). E uses the incoming mask with the two
first-hit marks and the silent wait start. D uses the
pair of bits on each gap between consecutive visible
episodes that both discharge multiple times. Count all
factors of this list, even those the scanner handles
directly. The first and last episodes are never paired
across the root. Empty lists print as 0/1 before taking
the minimum parameter value of one.

| Width | E site | E | D site | D |
|---:|---:|---:|---:|---:|
| 21 | 10 | 345/16 | 4 | 2/1 |
| 26 | 10 | 348/16 | 24 | 96/16 |
| 29 | 22 | 2419/18 | 20 | 255/11 |
| 31 | 23 | 28105/23 | 23 | 1420/11 |
| 35 | 23 | 54490/26 | 20 | 2649/13 |
| 36 | 25 | 3685/26 | 24 | 319/13 |
| 42 | 26 | 67953/34 | 24 | 2481/17 |
| 50 | 27 | 135871/39 | 20 | 5922/21 |

E is larger on these samples. On [open strips](rank-gap-strip.md)
the gap test can be exponentially costly even when all
individual marked masks have bounded factor ratios.

### First-hit labels

For either parity and \(n\ge2\), `--first-hits` compares
three versions of the incoming collision mask at each
site \(1\le j<n\). The only modified ticks are the first
hits of runs of ones. Use b for the run length and u for
the right neighbor's support at the start of the occupied
episode.

* **W** uses the [first-hit wait labels](rank-flux-waits.md).
  When the episode begins before its first hit, use 4 for
  a silent wait, 2 for a visible episode with a sole
  discharge and 3 for a visible episode with multiple
  discharges.
* **B** uses the [block criterion](rank-flux-blocks.md).
  Erase 2 at \(b>1\) and change 3 to 5 when u is one.
* **P** applies the [short-gap and transfer rules](rank-flux-sole.md#a-short-gap-rule)
  to B. Erase a remaining 2 when the preceding gap of
  collision zeros has length at most five or the preceding
  transfer determines u. Change 5 back to 3 when u can
  be recovered. The initial gap includes any trailing zeros,
  and the initial right support is zero.

The table gives the maximizing site and the exact ratio
of distinct factors to length in ticks for each column.

| Width | W site | W | B site | B | P site | P |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 10 | 345/16 | 11 | 379/17 | 11 | 379/17 |
| 26 | 10 | 348/16 | 11 | 382/17 | 11 | 382/17 |
| 29 | 22 | 2410/18 | 22 | 2365/17 | 22 | 2415/18 |
| 31 | 23 | 28623/24 | 23 | 27989/23 | 23 | 28909/24 |
| 35 | 23 | 55609/27 | 23 | 55331/26 | 23 | 56791/27 |
| 36 | 25 | 3685/26 | 25 | 3768/26 | 25 | 3749/26 |
| 42 | 26 | 67953/34 | 26 | 68373/33 | 26 | 69898/34 |
| 50 | 27 | 135871/39 | 27 | 137952/38 | 27 | 137426/38 |

P ties B at widths 21 and 26 and is smaller at the other
six widths. W has the smallest ratio in each row. Its
counting bound also depends on the retained gap check.
The B and P criteria each suffice on their own.

### Erasing silent waits

For either parity and \(n\ge2\), `--tokens` compares the
plain collision mask A against the two [first-hit scores](rank-flux-tokens.md#results)
that omit silent waits. A noncollision is 0 and a hit after
the first in its run is 1. The alphabets differ at first hits.

* **A** gives 1.
* **D** gives \(1+u+2I\), retaining whether the right
  neighbor was occupied at birth and whether this was a
  visible episode with multiple discharges.
* **E** gives \(1+u+2Q+4W\), with Q and W the visible
  length tests in the two directions of time.

D alone suffices to bound the work. With E the bound
also uses the [alignment scale](rank-product-alignment-census.md).
The table gives the maximizing site and number of distinct
patterns divided by length, separately for each alphabet.

| Width | A site | A | D site | D | E site | E |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 10 | 361/18 | 11 | 383/17 | 11 | 384/17 |
| 26 | 10 | 364/18 | 11 | 386/17 | 11 | 387/17 |
| 29 | 22 | 2703/22 | 22 | 2366/17 | 22 | 2327/17 |
| 31 | 23 | 29602/27 | 23 | 29055/24 | 23 | 28905/24 |
| 35 | 23 | 54194/29 | 23 | 55352/26 | 23 | 54707/26 |
| 36 | 25 | 3857/28 | 25 | 3676/25 | 27 | 3685/25 |
| 42 | 26 | 68414/36 | 26 | 68884/33 | 26 | 68798/33 |
| 43 | 25 | 1142029/38 | 24 | 1098706/33 | 24 | 1119012/34 |
| 50 | 27 | 136951/41 | 27 | 135073/37 | 27 | 134927/37 |

Both marked scores are within 14% of A in these nine
samples. This gives no general bound on the cost of the
marks. E can slightly exceed D even though a full D word
determines E. Computing W from \(I\lor T\) can use the
next birth, beyond the end of the substring being counted.
Similarly, recovering u from the earlier B encoding may need
the hit after the first one.

There are uniform one-sided bounds \(A\le E\le4D\) and
\(A\le D\le4B\) for these encodings. Either marked word
projects to A by testing for a nonzero letter. Given a
length-k substring in D, supply one bit for whether its first
letter begins a run and one bit for the next u beyond its
last run start. All first hits and all required T values
are then known, so at most four E substrings are possible.
For B, a 2, 3, 4 or 5 gives the corresponding D letter
immediately. A 1 becomes 2 precisely if it starts a run of
length at least two. The collision bits immediately before
and after the substring suffice for this test. Each bound
holds before maximizing over sites and lengths.

### Separating the wait list

The `--prediction` mode measures the
[prediction score F](rank-flux-erasure.md) and its
[two separate readings](rank-flux-erasure-split.md) at
both parities. Use \(P=[a>0]\). For F use the first-hit
letter \(1+P+2Q+4W\), for M use \(1+P+2Q\).
In J use one letter \((a,Q)\) per occupied episode,
skipping all positive waits with Q zero. Keep ordinary
episodes even when silent. Measure J in retained episodes,
F and M in ticks, without wrapping. Each cell below gives
the largest ratio over sites, before rounding.

| Width | F site | F | M site | M | J site | J |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 10 | 358/17 | 10 | 374/18 | 11 | 71/6 |
| 26 | 10 | 361/17 | 10 | 377/18 | 11 | 71/6 |
| 29 | 22 | 2494/19 | 22 | 2462/19 | 24 | 358/6 |
| 31 | 23 | 28469/24 | 23 | 28249/24 | 23 | 5180/11 |
| 35 | 23 | 53239/26 | 23 | 54673/27 | 23 | 8774/12 |
| 36 | 25 | 3821/27 | 25 | 3794/27 | 26 | 665/9 |
| 42 | 26 | 68795/35 | 26 | 69320/36 | 26 | 9761/10 |
| 43 | 25 | 1101062/34 | 25 | 1122372/35 | 25 | 143536/13 |
| 50 | 27 | 136703/40 | 27 | 135027/40 | 28 | 17229/10 |

M projects from F and can never exceed it. Here the
increase from M to F is below 2.2% in every row. J is
smaller than M in each sample. Neither comparison gives
a growth bound. At even widths bounding M reduces to
bounding the plain collision score by the parity test
on the full runs. At either parity we still need the
[window checks](rank-product-windows.md) when using F.

The U and V columns of the program give the scores
of two unmarked numerical lists. U uses all a values
from J. V keeps only those with Q one. Both retain
zeros on their respective lists. The [subsequence
theorem](rank-wait-subsequence.md) shows that M and V
suffice for prediction.

| Width | U site | U | V site | V |
|---:|---:|---:|---:|---:|
| 21 | 12 | 35/4 | 11 | 44/6 |
| 26 | 22 | 104/10 | 22 | 81/9 |
| 29 | 24 | 348/7 | 24 | 314/7 |
| 31 | 23 | 5328/14 | 22 | 4809/13 |
| 35 | 24 | 7492/13 | 23 | 7167/13 |
| 36 | 26 | 658/10 | 26 | 477/8 |
| 42 | 26 | 10645/14 | 25 | 7250/10 |
| 43 | 25 | 144142/17 | 25 | 120822/15 |
| 50 | 28 | 18317/14 | 28 | 12636/10 |

U is a projection of J. V deletes entries, so it
measures lengths on a different list. Its smaller
score here is an observation.

The final column, `+`, measures just the positive
waits from V. This is the [positive wait score](rank-wait-positive.md).
Together with M it suffices to bound F at both parities.
The preceding V list can contain long stretches of zeros
that are absent from this measurement.

| Width | Site | Positive wait score |
|---:|---:|---:|
| 21 | 13 | 9/2 |
| 26 | 24 | 96/14 |
| 29 | 24 | 244/8 |
| 31 | 23 | 2586/13 |
| 35 | 25 | 2998/10 |
| 36 | 24 | 423/11 |
| 42 | 25 | 4785/11 |
| 43 | 25 | 56125/13 |
| 50 | 28 | 7352/10 |

## What is measured

Take the inverse physical sweep from the packed root until its first
return. For each site i read three words at times 1 through p−1.

* **Occupancy** X is the sequence of values at i.
* **Support** S records whether each entry of X is positive.
* **Pair** W augments each entry of X with the current support at
  site i+1, using zero beyond the last site.

For each word the program prints the numerator d and length k maximizing
d/k, where d is the number of distinct length-k substrings. The last
three lines give the winning site, d, k and ratio for each alphabet.
Ties favor the earliest site, then the shortest length. At width 1 the
empty words give 0/1 by convention. The counter's parameter D is the
larger of 1 and the maximum occupancy ratio.

Each entry below gives the winning site followed by d/k. In particular
at width 69, D is 257778/28 at site 26. The head's occupancy maximum
is only 502094/3289. At site 15 it is 502124/3259, jumping at site 16
to 308109/95. The large internal values matter even when the head
history has long repetitions.

| n | Period | Occupancy | Pair | Support |
|---:|---:|---:|---:|---:|
| 28 | 7520 | 18 · 431/10 | 18 · 397/9 | 17 · 1236/48 |
| 31 | 115318 | 22 · 27394/16 | 22 · 27936/16 | 23 · 30894/29 |
| 35 | 201661 | 22 · 51110/17 | 22 · 52357/17 | 23 · 55664/30 |
| 40 | 21606 | 25 · 5387/17 | 25 · 5146/16 | 28 · 6334/30 |
| 50 | 439822 | 26 · 134441/28 | 26 · 135512/28 | 28 · 138838/42 |
| 69 | 1125011 | 26 · 257778/28 | 26 · 259996/28 | 27 · 280481/45 |
| 72 | 3778640 | 27 · 1416207/34 | 27 · 1426363/34 | 28 · 1504324/52 |
| 74 | 9950336 | 27 · 3493181/37 | 27 · 3518709/37 | 29 · 3793600/57 |
| 78 | 15711120 | 28 · 5836450/40 | 28 · 5872104/40 | 29 · 6134922/59 |

These are finite measurements. The growth of D remains open.

## How much information does the pair add?

On any inverse trajectory let y be the occupancy of one site, b the
support immediately to its right and a the support immediately to its
left. Outside supports are zero. For a positive y, the next occupancy
is 1+yb−a. This also holds at the last site, whose positive value
can only be one.

**Two endpoint bits suffice.** Given a length-k occupancy word and
the first and last b, the following rule fills all interior positions
in increasing time order. Write x,y,z for the occupancies one tick
before, at and one tick after the current position. Let c be the
preceding right support.

    if y > 0 and (y,z) != (1,1)     b = [z >= 2]
    otherwise                      b = [x >= 2] OR c

The first line follows from the positive update. For the other line,
if x=0 the right support persists through the tick since the gate
across this boundary does nothing and the next gate preserves
positivity on its left. If x>=2 then y<=1 forces c=0. The right
neighbor receives x−1, making b positive. If x=1 and y=0 the same
gate has c=0 and sends zero. The remaining case is x=y=z=1.
The first transition needs both neighboring supports equal. When
they are zero, the right remains zero. When they are positive, the
left remains positive because its positive right neighbor lets it
gain one before it can lose at most one. The second transition
then forces the right support to stay positive as well.

Thus every length-k occupancy factor has at most four pair factors
above it. **Four can occur.** At width 27, site 17 and inverse times
489, 954, 983 and 4705 the word (1,1,0,6,0,1,1) carries right bits
(a,0,0,0,1,1,b) for all four choices of a and b.

At even widths on the packed lap the final bit alone suffices.
The [two even sectors](defect-front.md) ensure that every one has
a positive neighbor, since it must belong to a pair of positive
odd entries. Hence a transition from one to one forces both
neighbors positive. Decode backwards, copying the next bit at
each zero and reading the bit directly from the transition at
each positive entry.

Write d_X(k) and d_W(k) for the factor counts at one site.
The projection gives d_X(k) <= d_W(k). In the other direction
the **maximum pair ratio is at most 3D**, and at even widths 2D.
For k>=3 each occurrence except the final possible one extends
by one occupancy. That extension and the initial bit determine
the first k pairs, by the interior rule and the given first bit.
Consequently

    d_W(k) <= 2 d_X(k+1) + 1 <= (2k+3) D <= 3 k D.

At k=1 there are at most two choices. At k=2 the first bit
determines the second if the first occupancy vanishes. Otherwise
the first bit is known except on (1,1), which excludes a right
support transition from zero to one. This leaves at most three
choices for any two-letter occupancy factor.

## Converting an occupancy grammar directly

The same decoder turns a binary concatenation grammar of g rules
for one occupancy word into a grammar with **at most 4g rules**
for its pair word, given the two endpoint support bits. It works
on the grammar alone. It never expands the word.

Before reading a letter y, maintain a bit c equal to the preceding
support OR the test that the preceding occupancy was at least two.
With next occupancy z, let

    read(c,y,z) = [z >= 2]    if y > 0 and (y,z) != (1,1)
                = c           otherwise.

For each nonempty rule U keep its first and last occupancy and
the bit P(U,c) just **before** its last letter for either incoming c.
Also produce four rules U[c,b] indexed by the incoming bit and the
prescribed support b on its last letter. The construction permits
unused variants with arbitrary boundary data.

For a leaf y, P(U,c)=c and U[c,b] emits (y,b). At a concatenation
U=V T let y be the last letter of V and z the first of T. Compute

    a = read(P(V,c),y,z)
    h = a OR [y >= 2]
    P(U,c) = P(T,h)
    U[c,b] = V[c,a] T[h,b].

The split is the only place where V needs a letter from T. These
equations therefore implement the decoder by induction. At the root
use the first observed right support as c and the last as b. For a
nonfinal first letter the known first support either passes through
unchanged or agrees with the forced transition. The final letter is
prescribed even on a singleton word. Empty histories stay empty.
Each rule takes constant work on grammar indices and site values.

## Counting all lengths in one scan

The program sorts all suffixes with a unique smallest sentinel by
induced sorting (SA-IS). For each real suffix count the length of
its longest common prefix with the preceding suffix in sorted
order. The first real suffix has common length zero. Let H(j)
count the suffixes with common length j.

Each distinct length-k prefix of a suffix occurs on a consecutive
interval of the sorted order. Its first suffix has common length
less than k. Exactly k−1 real suffixes are shorter than k and
also have common length less than k. For 1 <= k <= L this gives

    d(k) = H(0) + ... + H(k−1) − (k−1).

Kasai's scan accumulates H in text order. Removing the first letter
of a suffix and its predecessor leaves an ordered pair sharing all
but at most one of their common letters. The next comparison can
therefore start at that reduced length, so all extensions together
take linear time. The maximum uses integer cross products.

The suffix calculations take O(n(L+n)) word operations over all
sites. For linear working space O(n+L) the program regenerates the
orbit for each batch of eight sites, costing O(n²(L+1)) operations
overall. This measurement requires the literal trajectory.

Run the [checks](test_local_history_measure.py) with

    python3 -m unittest test_local_history_measure

They compare all site maxima through width 20 with sets of substrings
of reversed forward laps. The reconstruction tests use every Catalan
state through width 8, complete packed histories through width 24
and the four-way example above. They also convert grammars with
shared subwords at every site through width 19.
