# Changing scanner width without a separate silent component

**Theorem.** Given any [cap-six program](frontier-six.md) of
physical width N, its action on all circuit inputs can also be
compiled at any width

    n >= N + 3800000000000

with the same occupancy bound, terminal silence, and membership
in the [stopped root basin](scanner-basin.md). The common period
multiplier changes and is computable by the same clock formula.
The cost of constructing the compressed program is polynomial in
the original circuit size and the bit length of n.

Consequently, for **every sufficiently large width**, the ordinary
sweep on the stopped root basin already has exponentially many
distinct primitive periods. Even the order of its restriction to
silent cap-six cycles in this basin is doubly exponential. This
domain consists of ordinary states reachable from the root by
allowing a choice of two sweeps. On the canonical orbit itself
one always takes the ordinary sweep.

## 1. Three width changes

The [compiler](frontier_six.py) takes two optional nonnegative
parameters. Add an arbitrary number of pairs of ordinary A and B
exchange instructions to the final filler, increasing the lane
length L by the same number. All nonlinear sites retain their
addresses and pass times. The separation and no-wrap inequalities
of the simulation still hold at the larger L with zeros filling
the extra wire space. The second parameter increases the marker
by multiples of 105 zero letters. The four physical registers have
ordinary periods 15,15,3,7, respectively, and each zero letter uses
1627 sweeps on them. This preserves the final register and the
unique longest zero run. The same instruction and marker support
checks therefore still apply.

Each tape letter costs 543 physical sites plus its mass, up to a
single constant shared across all programs. The resulting prices
of the four instructions are as follows.

| Instruction | Price |
| --- | ---: |
| Ordinary A | 96494364 |
| Ordinary B | 97263267 |
| Starred A | 200345849 |
| Starred B | 200352904 |

Thus one extra pair adds P=193757631 and one marker extension adds
H=57015. Their gcd is three. Each circuit gate replaces twelve
ordinary A and one ordinary B by their starred versions, a net
price G=1349307457 at fixed L. This is one modulo three.
The third change is to put two or four NOT gates on wire zero
at the beginning, preserving the circuit permutation.

For these first gates the B-address drop within one gate is 31
and the drop between two such gates is four. The jump to the old
first address adds at most 14. Even for four new gates the total
increase of L is at most 4(6 times 13 + 31 + 4)+14 < 467. This
bounds the width increase by 467P+4G.

## 2. Selecting the parameters

Use d pairs of NOT gates for d=0,1,2, chosen so that 2d=n-N
modulo three. Reprice the circuit and let g be the remaining
gap. Take the unique integer j in [0,H/3) with

    j (P/3) = g/3 modulo H/3.

Add j ordinary pairs and (g-jP)/H marker extensions. The latter
count is a nonnegative integer since

    (467+19004)P + 4G = 3778052063029 < 3800000000000.

This proves the claim. In particular use the
[period program](period-spectrum.md) with the largest b whose
width N leaves this slack. The [constructor](scanner_width.py)
returns a fitted circuit for all 2^b period multipliers, with
b=Theta(n). Its width is exactly n, and there is no second
component beyond a permanently empty site. Apply the same lcm
argument for the order, and the [interval bound](interval-spectrum.md)
for descriptions of its orbit sizes.

Run `python3 -m unittest test_scanner_width test_scanner_basin test_frontier_six`.
The [tests](test_scanner_width.py) check the prices, all residues,
new circuit applications, compressed mass and length even with a
marker extension count of 10^30, and the period program constructor.
