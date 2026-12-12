# Exact lap counting with gaps in the correction ranks

Use the [cyclic colex increment](colex-sweep.md) D and **any**
fixed word Q of the corrections N_i. Repeated ranks and changes
of order in the word are allowed. A tick applies D then Q.
Let w be the longest consecutive run of gate indices occurring
in the word, ignoring multiplicities and the two identities
N_1,N_2. Take w=0 for an empty support.

**Theorem.** From n and a word of length L one can compute the
primitive period of O_n and the exact number of terminal-one
visits in

    poly(n+L) binom(n+w,w)^2                               (1)

bit work, including all preprocessing. The bound is polynomial
for fixed w and subexponential for **any w=o(n)**. For example
one may retain all but the multiples of ceil(sqrt(n)). This
deletes only O(sqrt(n)) corrections. The count is for the
specified modified system.

For Q=N_1,...,N_(n-1) in chronological order the same algorithm
returns the desired Snaperz counts. But then w=n-3 for n>=3,
the bound does not give a subexponential algorithm and the
literal recursion still expands the entire lap. The automatic
separation in Section 2 is where the missing ranks matter.

## 1. Carry to a specified digit

A word belongs to E_l when its initial l-1 cells are singletons.
Use digits s_j equal to the mass of its first j cells. At E_l
the first l-1 digits are all reset, s_j=j. The increment D
carries into digit l precisely when s_j=j+1 at every j<l.
Carry into n wraps around to O_n. This includes n=1.

Every correction fixes the first branching cell (the first
occupancy >=2) and all preceding singletons. Therefore a tick
ends in E_l exactly when its D carried into l. This gives
existence of the following subproblem on **every** input in E_l,
since the tick is a permutation and the input eventually recurs.

    advance(l,x): stop immediately before the first tick
                  carrying into l, allowing zero elapsed ticks.

Return the stopped state, elapsed duration and number of terminal
visits in the elapsed half-open interval. At l=1 this is the
identity with zero costs. At l=k+1 repeat the following loop.

1. Call advance(k,x), adopting its state and adding both costs.
2. If s_k=k+1, the pending carry reaches k+1. Return immediately.
3. Otherwise let t=s_(k+1), and take u=t if s_k=k, or u=s_k-1
   otherwise. Advance one tick, charging the terminal bit of the
   current state. D replaces the first k+1 cells by

       1^(k-1) || (u-k+1, t-u).

   The first branching cell is k-1. Execute Q and continue at E_k.

Start with advance(n,O_n). The pending wrap contributes one tick
and its source terminal bit. Since Q fixes O_n, this is precisely
the first return. On the ordinary sweep the terminal count modulo
two gives epsilon at n>=2, with epsilon zero at n=1.

## 2. A frozen particle during the entire call

Number particles from one with positions p_1,...,p_n, and add
p_(n+1)=n. Call a particle fixed if its moving correction is
absent, including particle 1 and the virtual particle. A rank
gate i moves only particle i+1. In a call at E_l set

    s = s_l,
    c = first fixed particle with index >s.

The entry positions are 0,...,l-2 for the first l-1 particles,
then l-1 for particles l,...,s. In particular p_c>=l.

Throughout the elapsed part of the call **p_c stays fixed**.
Every D stops at some digit j<l, so it only changes occupancies
at sites 0 through j, strictly below l. No correction moves c.
By induction the entire suffix of particles starting at c is
outside the reach of all these increments. Its controls are
strictly to the right of each new first branching cell, so
every correction there acts as an ordinary H gate. This suffix
evolves autonomously by the same rank word on every elapsed tick.

Conversely all actions on particles before c need at most p_c
as a right guard. No gate across c can move it. The stopping
test and all carry lengths up to l depend only on this prefix,
since they concern the first l sites. Hence the elapsed duration
and prefix endpoint are independent of all positions after c.

Memoize just this prefix calculation. For a representative
completion one can put every omitted particle i at i-1. If
c>=n, the computation also gives the correct terminal visits.
Otherwise compute the actual suffix endpoint and terminal count
by the next step.

## 3. Powers to the right

Partition the support of Q into maximal consecutive intervals
[a,b]. Distinct intervals touch at most in fixed particles when
we include their guards. The gates in an interval read only
particles a through b+2, and move only a+1 through b+1. Any
two intervals therefore commute. On the autonomous suffix use
every interval with a>=c. Retain the original order, including
repetitions, inside that interval.

Memoize the endpoint of 2^h iterations on this local position
tuple, including its guards. At h=0 apply the local H gates.
At higher h compose two calls of exponent h-1. For the interval
moving the last particle also memoize the terminal visit count,
adding it under composition. If there is no such interval,
multiply the fixed terminal bit by the elapsed duration. Read
the binary digits of that duration to finish the query.

These isolated words have weakly increasing positions, hence
at most binom(n+w+2,w+2) possible keys per interval and exponent,
up to a polynomial factor for boundary conventions. Durations
never exceed C_n, so just O(n) exponents suffice. The calls use
only actual elapsed times or powers bounded by those times.

## 4. Bounding the nested loops

Put M=binom(n+w,w). Each prefix key in Section 2 is determined
by l,s and the weakly increasing positions of particles s+1
through c. There are at most w+1 of these, so the total number
of keys is poly(n) M. For each such key the computation fixes
a representative completion.

Consider the successive E_(l-1) loop starts for this computation,
with l>=2. Let f be the previous fixed particle before c.
At entry p_f<=l-1, and this persists during the call. Corrections
fix f and every increment acts within the first l sites. At an
E_(l-1) start the first l-2 particles are at their prescribed
singleton sites. All further particles through f have just two
possible positions, l-2 and l-1, in sorted order. The interval
strictly between f and c contains at most w particles, with at
most M possible sorted position lists. This also covers f<l-2
since the additional known particles only reduce the count.

Two such loop starts cannot have the same prefix through c. If
they did, the remaining time until stopping would be identical,
by autonomy from the right, whereas every continuing loop uses
at least one tick. Thus there are at most poly(n) M passes per
key. Each pass makes one lower call, evaluates at most polynomially
many binary powers by table access, and does polynomial local
work. The total number of distinct power table entries is also
poly(n) M. This gives the quadratic bound in M with dictionary
operations of polynomial bit cost. This includes the full
table construction. Ordered dictionaries or binary tries suffice for
a deterministic bound. The Python prototype uses memoization
dictionaries. Since log M=O(w log(1+n/w)) when w>0, the claimed
subexponential regime follows.

The construction permits exponentially long laps with very few
calls. At n=96, keeping all ranks except multiples of four, the
[code](colex_carries.py) obtains period 50,331,648 and 4,194,304
terminal visits with 209 distinct prefix calls, 263 passes and
5,180 power entries. A [product identity](colex-split.md) also
evaluates this family directly.

## 5. Checks

Run `python -m unittest test_colex_carries`. The tests cover all
rank subsets through width nine, repeated and reordered words,
ordinary periods and integer terminal counts through width 21,
empty supports through width 57, and periodic omissions through
width 160. The [full-expansion implementation](colex_sweep.py)
is used as an independent comparison for the small variants.
