# Four leading ones at arbitrary width: exact transport to F_(7,5)

The first-return rule behind the complete
[seven-cell counter](seven-prefix-four.md) extends to every suffix width.
For a nonnegative word u, put H(u)=1^4||u. A positive first H return takes
two head-one returns when u is empty or begins with zero, and four when
u begins positively. Its endpoint, elapsed time and exact terminal-one
count can be computed in polynomial time in width and binary mass.

The positive branch is conjugate to the existing F_(7,5) family. This
identification retains that family's unresolved iteration cost. It also
provides the exact integer observation correction, including arbitrary
mass inputs on which terminal occupancies need not be bits.

Implementation: [prefix_four_return.py](prefix_four_return.py).

## 1. The all-width first return

Let A be the ordinary sweep, P the sweep on all but the first suffix
coordinate, and E(a,z)=J^a(0,z), where J adds one to the head and sweeps.

If u=(0,z), the zero is a permanent separator. The four-one prefix has
primitive period six, and the remaining suffix evolves independently.
Consequently

    H(0,z) -> H(0,A^6 z),     clock 6.

The prefix has head one twice per six-cycle, hence there are exactly two
positive head-one returns. The empty suffix has the same six-clock prefix
cycle, with one terminal-one visit.

Now suppose u has positive head and write A^5 u=(h,w). Positivity of the
head is preserved by A, so h>=1. The certified width-four
[unimodal kernel](unimodal-return-kernels.md) gives

    A^9 H(u) = (h+4,0^4,A^4 w).

For completeness, the prefix states at times one through five are
2020,1300,4000,3100,2110. At times six through nine they are

    (1,1,1,h+1), (2,0,h+2,0), (1,h+3,0,0), (h+4,0,0,0).

The last prefix coordinate stays zero before the first contact, so the
suffix takes its five independent sweeps. The next three falling steps
give the displayed collapse. This finite prefix calculation is independent
of suffix length, including a single-cell suffix.

Expanding the final head for h+3 more sweeps reaches

    H(E(h,A^7 w)).

The complete positive first-return formula is therefore

    G = E P^7 A^5,        clock(u) = head(A^5 u)+12.       (1)

The positive head-one return times are 2,6,8,h+12. The intermediate
prefixes at those times do not have four leading ones. Between them the
physical head is greater than one. Thus (1) is a positive first H return,
and no intervening state satisfies the broad Q predicate
x_0=x_1=x_3=x_last=1. In particular every Q visit on such an orbit has
third coordinate one as well.

The implementation evaluates two or four exact head-one excursions,
including their pre-sweep terminal-one observations. An independent
algebraic implementation evaluates (1) using five full sweeps, seven
tail sweeps and saturated exchange. Both charge their actual operations.

## 2. Normalization and the clock correction

For positive-head v, set u=Ev and F=P^7 A^5 E=F_(7,5). Then

    G(Ev)=E(Fv),
    clock_G(Ev)=head(Fv)+12
               =weight_F(v)+head(Fv)-head(v),
    weight_F(v)=head(v)+12.                              (2)

Exchange and its inverse take polynomial work in width and binary mass.
The clock correction in (2) telescopes over every complete cycle.

This includes the canonical problem without discovering its orbit:
E(m,0^(m-1))=1^m, so H(E R_m)=O_(m+4). The normalized source is precisely
the root of the already certified F_(7,5) problem.

## 3. Exact terminal-one transport

For v=(a,z), define the existing normalized zero-section decoder

    D_4(v)=(a+4,0^4,A^-3 z).

There is an exact phase passage

    A^(a+3) D_4(v)=H(Ev).                                (3)

Let eta(v) be the number of terminal-one pre-states during (3). If
v'=Fv, let V_H(Ev) count the corresponding H excursion and V_D(v)
count the zero-section excursion. Decomposing the same physical interval
at its two section phases proves

    V_D(v)=V_H(Ev)+eta(v)-eta(v').                        (4)

This is an integer identity, not just a parity identity. Summing (4)
around a full cycle preserves the entire count; reducing it modulo two
preserves the pulse-count bit. Using raw terminal occupancies on arbitrary
mass shells would give a different observable.

The phase count is cheap. With m=|v| and h=a+3, explicitly inspect the
first min(h,m+3) pre-states. The cleared-tail first zero reaches the
terminal position after m+2 injections. Later terminal occupancies are
0,1,2,..., so the only omitted terminal-one contribution is

    [h>m+3].

This proves the phase shortcut for every binary a, including m=1.
The normalized edge implementation applies (4), returns the decoded
endpoint and checks its ordinary clock a+12.

## 4. Cost, validation and next use

Each constructor above uses O(m^2) gates on O(log(M+2))-bit occupancies.
No constructor loops over the mass-sized head or the returned physical
clock. Iterating these constructors over a full canonical cycle still
pays for every H or F return; no subexponential iteration theorem follows.

The [audit](results/prefix-four-return.json) checks:

* 2001 nonempty-suffix first returns, across widths one through five and
  masses zero through eight, plus the empty suffix;
* 1286 exact phase/observation transports, with integer corrections from
  -8 through 8, including both signs;
* 165 agreements with the previous seven-cell unbounded return table;
* complete canonical counts at widths 5 through 20, including independent
  midpoint-parity comparisons;
* ten binary controls, with suffix widths up to 37 and free parameters
  of roughly 1000 bits, using independent algebraic endpoint and clock
  calculations rather than ordinary long-orbit replays.

The first-return and phase controls use 48000 ordinary sweeps / 357216
gates. The separate canonical reference uses 3605 sweeps / 57518 gates.
The six-prefix-sweep and three-fall kernel certificate costs thirty local
gates. Seventeen related tests pass; the later eight-cell extension raises
the combined suite to twenty-three.

The next constructive use is the
[eight-cell controller](eight-prefix-four-controller.md): it uses this
all-width return to sum exact passages onto a section with two small
coordinates. A complete counter on that section remains to be built.

```sh
python prefix_four_return_audit.py
python -m unittest test_prefix_four_return test_double_one_return \
  test_seven_prefix_four -q
```
