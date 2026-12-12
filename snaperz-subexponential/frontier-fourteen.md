# A ternary lift and a bound on chains of fourteen-tick signals

Use [physical prefixes](frontier-tower.md) in inverse time.
Try the two packets of duration fourteen
```text
1   --0.....2.....
0   ..............
```
at consecutive cuts, each with a temporary two-site cap.
The packet phase can vary between cuts.

**Theorem.** In an erodible trajectory there are at most
**six consecutive extensions** between such positive-width
prefixes if each adds at most ten retained sites. Each extension
in such a chain must add exactly ten. This allows different
local dynamics and arbitrary delays at every link. A finite
graph proof follows below.

This packet comes close to giving a radix-three version of
the [base-four divider](frontier-divider.md).
The following ordinary words, with two temporary sites included,
give two successive lifts. The last column specifies the first
tick of the sole one packet on each primitive lap.

| Word | Period | Tick |
|---|---:|---:|
| `111111` | 14 | 0 |
| `1111150202000011` | 42 | 12 |
| `11111502020000113010510000` | 84 | 80 |

[Direct tests](test_frontier_fourteen.py) check all phases,
contacts, packet symbols and retained-site agreements.

## The small component

Here are seven possible twelve-site rows. The bit in the last
column is the flag associated with the row.

| Row | Word | Flag |
|---|---|---:|
| \(Z_0\) | `130200311100` | 1 |
| \(Z_1\) | `113100311100` | 1 |
| \(Z_2\) | `310200311100` | 1 |
| \(B_0\) | `510400000011` | 0 |
| \(B_1\) | `315100000011` | 0 |
| \(B_2\) | `115111000011` | 0 |
| \(B_3\) | `150202000011` | 0 |

An idle packet advances the subscript cyclically within its
letter. A one packet is available on the cycle
\[
                  Z_0\to B_0\to B_3\to Z_0.
\]
The new flag is emitted with delay twelve ticks. Over one
slot the actual output consists of the last twelve symbols
of the old flag packet and the first two of the new one.
The tests verify all ten transitions by literal updates.
The first lift in the table uses the three-cycle.

The two idle orders impose constraints. For example, an
output containing both bits has one runs of length one
modulo three and even zero runs. A one run starts on arrival
in \(Z_0\) and any extra time before departure consists of
idle triples. During a zero run each move from \(B_0\) to
\(B_3\) costs one active or three idle slots, followed by
one slot to return to \(B_0\) or to leave for \(Z_0\).

Suppose now that all incoming zero runs are even as well.
Between arrivals in \(Z_0\) the input, starting with the
arrival-producing one and ending just before the next, is
\[
                        1\,0^{6u}\,1\,0^{4v}\,1\,0^{4w}.
\]
Indeed extra time at the Z states is a multiple of three
and even. At least one move from \(B_0\) to \(B_3\) must
be active, since otherwise the final zero run has length
three modulo four. Two consecutive active moves of that
kind would have a zero run of length one modulo four between
them. Thus there is exactly one, with full four-idle circuits
on either side, starting at \(B_0\) before the move and
\(B_3\) after it. The output is
\[
                   1^{1+6u}0^{2+4v+4w}.
\]
In particular three consecutive mixed-output copies cannot
work. The third would see each positive zero run of length
two modulo four. This forces \(v=w=0\) in its parsing, so
the input one runs have lengths divisible by three, contrary
to the second copy's rule.

## Exhausting the other components

The verifier [frontier_fourteen.cpp](frontier_fourteen.cpp)
also covers links outside this small component. Every
positive-width proper prefix here has at least one active
packet. Otherwise its last retained site is permanently zero
by the wildcard rule. This is impossible for width one, and
at larger width the preceding cut would have surplus at least
one forever. Moreover the prefix height at each slot boundary
is zero. Within each packet it only rises from the starting
value and returns to it, and contact is required somewhere.

For \(1\le k\le10\) enumerate all Catalan rows of width
\(k+2\) at the input slot boundary, as the preceding retained
height is zero. Apply each input packet with the inverse
replacement rule and record the outgoing signal after site
\(k\) at each tick. Record a mask of the \(k\) new retained
cuts making contact inside the slot. For each output lag
\(h=0,\ldots,13\), add a stored bit to the vertex. Accept
an edge with new stored bit \(b\) if its recorded signal is
the last \(h\) letters of the old bit's packet followed by
the first \(14-h\) of packet \(b\). Label it by its input
bit and by \(b\). This covers all phases up to whole-slot
reindexing.

A periodic realization lies in a strongly connected component
whose internal edges jointly witness every contact and a
one for both input and output. The verifier obtains no such
component for \(k<10\). At \(k=10\) it obtains one per lag,
except for two at lag twelve. In every case keeping only
edges with output one destroys viability, so each output
contains both bits.

Call the seven-state component at lag twelve \(\beta\).
The direct table gives a strongly connected subgraph with
all contacts, so the component sizes and edge counts certify
that it is the full small component. Call the other component
there \(\alpha\) and any component at another lag \(\gamma\).
The verifier checks the following facts.

1. An \(\alpha\) output has zero runs of length five or
   at least fifteen. Call this constraint \(A\), and write
   \(I\) if in addition the ones are isolated.
2. A \(\gamma\) output has isolated ones and zero runs of
   length one or at least fifteen, with no factor `10101`.
   Call this constraint \(G\).
3. Input satisfying \(A\) excludes \(\alpha\). Input satisfying
   \(G\) excludes \(\alpha\) and every \(\gamma\).
4. Consecutive \(\beta,\alpha\) produce output satisfying \(I\).
   Two consecutive \(\beta\) exclude **every** further link.
5. On input satisfying either \(I\) or \(G\), a \(\beta\)
   excludes \(\alpha\) and all \(\gamma\) at the next link.

For the first two checks it suffices to exclude finitely
many short factors on paths inside a component. For the
others compose graphs by matching emitted bits with incoming
bits. A shift by any number of slots is harmless because
the paths are bi-infinite. Use counters for the zero runs
in \(A,I,G\), saturating at fifteen and remembering the
preceding short gap for \(G\). At each composition require
a one on every internal wire and all contacts of the last
column. Dropping earlier contact requirements only enlarges
the graph. Pruning to components satisfying those necessary
conditions is therefore safe. For item 4 the first assertion
only needs exclusion of `11` in the composed graph, since
the zero-run rule already holds.

After a \(\gamma\) there can be at most two further links,
both \(\beta\). After an \(I\) output there can be at most
three, since the next link must be \(\beta\) or \(\gamma\)
if present. Starting at \(\beta\) there are therefore at most
five links including that first one. Starting at \(\alpha\)
adds at most one more.

Run with assertions enabled.
```sh
c++ -std=c++17 -O2 frontier_fourteen.cpp -o /tmp/frontier-fourteen
/tmp/frontier-fourteen
python -m unittest test_frontier_fourteen
```
