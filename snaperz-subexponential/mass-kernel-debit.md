# Forward wall recursion with a debit limit

The [counter](mass_kernel_debit.py) computes every projected wall
interval by the same recursion, with no mass cap. Only forward QW
steps of [ordinary walls](wall-stacks.md) are needed, on both parities.
Birth and free times travel with the address, so there is no separate
recursion for labels.

## One step

Use the address x and its birth B(x), initial free time g(x), and
run length L_m(x) = m-B(x)+g(x) at mass m. The QW step to y takes
time t = D_m(x)+L_m(y) and contributes L_m(y)+1 positive visits.
Its [debit](mass-kernel-lift.md) is

    d = t+sum(y)-sum(x).

An address of birth m is fresh. At lower birth it is old. Denote
a step by its result (y,t,L_m(y),d). Empty x gives (x,m,m-2,m).
Otherwise write x=(p,v), a=m-B(p). The following formulas also
supply B and g at the result.

* If v>a, put y=(p,v-a-1), B(y)=B(p)+1, g(y)=0. Then t=a+1, d=0.
* If 0<v<=a, put r=m-v. Take a single step from p at mass r with
  result (z,s,L,c). Write D=s-L. Put y=(z,L), B(y)=r+1 and
  g(y)=D-1. Then t=v+D, d=c.
* For v=0 take at least one step from p at m, continuing until
  the first old address z. Write T,c for the total time and debit.
  Put r=B(z).
  * If g(z)>0, put y=(z,g(z)-1), B(y)=r+1, g(y)=0. Then
    t=T+1-g(z), d=c.
  * If g(z)=0, take one further step at mass r from z, with
    result (u,s,L,e). Write D=s-L. Put y=(u,L), B(y)=r+1,
    g(y)=D-1. Then t=T+D, d=c+e.

For v>0 the outside mate W is (Qp,L_m(p)-v) with duration 2.
Applying Q on the low or high part of that stack gives the first
two rules. For v=0 the outside mate is (Qz,0) with duration
2+T-L_m(z). The walk to z terminates since p is old and QW is
a permutation. The two formulas for Q at this mate give the last
two rules. In every case subtracting digit sums gives the displayed
debit. These formulas alone prove nonnegativity by induction.

In particular, under a limit w>=0, take successive substeps with the
remaining debit limit. If a necessary substep fails, the whole step
fails. For v=0, after the first step, the possibly long walk through
fresh addresses calls the interval algorithm below.

## Carrying the labels

At each prefix of length i, store the exact birth and a value f_i
for the initial free time satisfying

    min(g_i,R_i) <= f_i <= g_i,
    R_i = len(x)-i+sum(x[i:]).

Here g_i = g(x[:i]). The [scheduled pull](mass-kernel-forward.md)
of the marker through site i+1 starts at phase R_i. In particular
the terminal clock is zero. At an eligible digit k, where R_k<=f_k,
write x=(p,w,u), len(p)=k. Project onto u by taking the records
at i>k, subtracting B(p)-1 from the births and replacing each
f_i by min(f_i,R_i).

This projection is valid for **every** prefix of u. Indeed each
of their forward schedules occurs inside the independent interval
through R_k. In the decoding identity for a shorter prefix, its
clock at k can only be smaller. Hence the same birth translation
applies. At a scheduled pull, the free time counts the idle ticks
immediately before it. If the last incoming push is visible among
the R_i ticks, both free times equal the idle count. Otherwise
both are at least R_i. This proves the truncation rule.

For a step or path from x to y in t ticks, each scheduled time
satisfies

    R_i(x) <= t+R_i(y).                                       (1)

Indeed the earlier marker cannot fall behind the later one. At
equal site they use the same next pull, and each left move has
length one. At equality the prefix is unchanged, since it is read
at that same pull. Carry forward f_i at each such prefix. At strict
inequality the output must supply the **exact** g_i of y.

The recursion maintains this stronger rule. In a direct step the
terminal time advances, and its g is obtained exactly. On the other
prefixes, deleting the last digit reduces (1) to the same comparison
for the indicated shorter path. For example, when 0<v<=a the two
clocks lose 1+v and 1+L, and t+L-v=s. When v=0 and g(z)>0 the
difference uses t+g(z)-1=T. The other cases are immediate from the
formulas. Thus g(z) at the intermediate old address is exact even
if the input carried only a lower bound. Composition preserves the
rule by (1).

In an affordable lift, the right addresses evolve independently
through the output schedules. Every strictly advanced right pull has
an earlier pull through the same site in that interval. The arriving
push and the full subsequent idle count are therefore visible to
both walls, giving identical exact g. Translate births back by
B(p)-1. Restore the input f_i at every unchanged schedule, including
those on the right, since projection may have discarded some of this
information. The same restoration upon cache replay allows keys by
mass and digits alone.

## Maximizing an interval

At a fresh address try eligible pivots k from right to left until
one pays for a single projected step with limit x[k]. The projected
mass is B(u). If none fits, take the direct step under the caller's
limit. Otherwise the lifted step has debit zero. When querying a
whole interval, extend that lift to the maximal path of the projected
wall with total debit at most x[k], stopping also at the first old
endpoint. For a projected path of debit c ending at z the output is

    (p,x[k]-c,z).

The full time, number of steps and positive count are inherited.
These claims follow by iterating the [forward test](mass-kernel-forward.md).
Whether the endpoint is old is preserved by the birth translation.
Each lifted path costs zero in the full problem. Old starts use only
the single direct step.

The procedure `run` follows such moves up to the first old endpoint
or the first step exceeding the remaining limit. It composes known
moves into powers of two, clipping every power at the first old
endpoint. It never evaluates an unknown move just to complete a power.
A positive-length cycle has strictly positive total debit. Thus every
finite limit terminates. All nested searches use shorter addresses.

On the diagonal start with the all-zero name. Its births are
2,3,...,n and its free times are the [first packed runs](wall-kernels.md).
Continue until the first return. A lifted path cannot pass through
the origin strictly inside it, since each step decreases the digit
sum by its positive duration. The limit 4^(n+1) exceeds any one-step
debit by the composition bound on sweep and stopped states.

    from mass_kernel_debit import DebitWall
    table = DebitWall()
    print(table.count(35))
    print(table.outer, list(table.choice.values()).count(None))

Run `python -m unittest mass_kernel_debit_test`. Tests compare all
steps through mass eleven with the reflection recursion, including
clipped free times, failed budgets and exact cache replay. Interval
checks through mass ten also exercise powers and lower-birth stops.
