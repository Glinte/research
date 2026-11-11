# Assemble a completion from smaller closed suffix powers

Let x be an erodible Catalan state of width n, with deletion-time code
C(x)=(d_1,...,d_n), and put d_0=0. Its completion is B(x)=A^H(x)x,
where H(x)=d_n. The following constructs the entire weighted completion
from the supplied code, using ordinary powers only at widths below n.
It does not assume those powers, or the construction of C(x), are free.

## 1. An exact recurrence for endpoint and terminal count

Start with z_0=empty. For j=1,...,n, put

    g_j=d_j-d_(j-1)-1,
    y_j=A_(j-1)^g_j(z_(j-1)),
    z_j=A_j(1 || y_j).                                  (1)

An empty state stays empty and has terminal count zero. Then

    B(x)=z_n,  H(x)=d_n.                                (2)

For a state z, let V(z,g) count terminal ones after its first g positive
ordinary sweeps. The terminal count of the completion interval is

    sum_(j=1..n) [V(z_(j-1),g_j)+(z_j)_last].            (3)

In particular the first wait g_1 contributes no endpoint work and no
terminal visits. It still contributes to the elapsed clock d_n, and
its value may be expensive to determine.

**Proof.** At each time t, retain the eroding prefix u_t=G^t(x) in the
ordinary state A^t(x), and write the latter as u_t||z_t. Both parts are
Catalan. If the isolated sweep of u_t has final zero, the boundary gate
is inert and the suffix takes an ordinary sweep. If it has final one,
that cell leaves the retained prefix and becomes a prepended singleton
of the suffix. Its boundary gate and the remaining gates perform exactly
A(1||z_t). Thus

    z_(t+1)=A(1^b_t || z_t),

where b_t is the prefix's deletion bit. The suffix grows by one cell at
each d_j and never deletes a cell. At d_n the prefix is empty and this
suffix is the whole ordinary state. The ordinary terminal bit is the
suffix's terminal bit whenever the suffix is nonempty; before the first
arrival the full terminal bit is zero. This proves (1)--(3).

The growing-width drive is the previously used
[D_b operation](wave-arrival-absorption.md). The new application is its
composition over the complete deletion code to evaluate the synchronized
completion query. The earlier deletion-code insertion P instead used an
erasing queue G after each arrival; that is a different endpoint problem.

## 2. Paid cycle reduction for the smaller powers

For each requested power A_k^g(z), replay until either g sweeps are done
or z first returns. In the latter case the observed period p and its
terminal count v permit complete periods to be skipped arithmetically;
replay the final remainder. This uses constant state storage and at most
min(g,2p-1) literal sweeps when g>0, and none for g=0. The complete
period must be discovered before it is reused. No global cycle catalogue
or supplied period is assumed.

The arrival steps in (1) take n(n-1)/2 local gates in total. All unforced
power calls have width at most n-1. For a valid deletion code, a stronger
bound follows from its remaining eroder. After k deletions that eroder
has width n-k, so its next positive deletion occurs within at most
C_(n-k) ordinary sweeps. Otherwise its ordinary cycle would be silent,
contradicting erodibility. Hence

    g_(k+1) < C_(n-k),  0<=k<n.

The closed suffix has period at most C_k. Its literal power work is
therefore at most min(C_(n-k),2 C_k), up to a harmless subtraction of
one. Using C_m<=4^m and summing the geometric bounds on either side of
k=n/2 gives

    O(n 4^floor(n/2)+n^2) local gates,
    2^n poly(n) bit work,                               (4)

for assembly from a supplied valid n-event code. All clocks have O(n)
bits: H(x)<=sum_(m=1..n) C_m by the same first-deletion argument.
This is an exponential upper bound for one conditional endpoint
calculation, not a subexponential counting algorithm or a bound on
constructing the input code.

For arbitrary strictly increasing supplied arrival times, (1) still
evaluates the corresponding growing closed queue exactly. The remaining-
eroder bound in (4) specifically requires that the times are C(x) for a
width-n erodible state. The assembler need not solve code validity to
evaluate a supplied arrival sequence.

## 3. What this removes and what remains hard

The completion interface previously required a full ordinary power at
the erasure clock. Equations (1)--(3) replace that operation by n smaller
power queries and n one-step arrivals, retaining both endpoint and parity.
It is therefore possible to audit endpoint reconstruction separately
from discovering the deletion times.

The first experiment on the saved width-50 and width-69 completion
sources confirms substantial savings in this conditional reconstruction.
Exact construction and verification costs will be recorded with the
implementation audit. Computing the supplied codes by literal erasure
still costs H(x) sweeps and retains the long first-deletion bottleneck.
No complete-counter runtime improvement follows from counting only the
small number of reconstruction steps.

The next unresolved scalar task is to construct the needed deletion
times, or sufficient certified residues for the powers and terminal
parity together with the final clock. Merely supplying those residues
from an earlier full simulation would hide their construction cost.
