# HeFESTo Stability Fixes for Extreme P-T Conditions

Date: 2026-03-19

## Problem

The code hung indefinitely or crashed at extreme P-T conditions (e.g., P=0 GPa, T>3700 K)
where many species become spinodally unstable. The root causes were:

1. SLSQP's internal NNLS solver oscillated on near-singular constraint Jacobians
2. The nlfeas combinatorial search corrupted global state on failure
3. Several routines crashed when nnull (null-space dimension) was zero or negative

## Commits

### Commit 1: Fix hangs at extreme P-T conditions (5848897)

Files: nlfeas.f, nlfeasopt.f, nlmin_L.f, gibmin.f, petsub.f, makefile,
       PTfind.f, gspec.f, zeroin.f, zeroint.f

Three categories of changes:

**nlfeas.f** -- Short-circuit the combinatorial phase search when all single-phase
attempts produce rank-deficient systems (nnull < 0 or nnull != nnulls). Previously
the code ground through ~3300 pair and triplet combinations that were guaranteed to fail.

**petsub.f** -- Fixed a logic bug in the do-81 phase-addition loop. The loop used an
`add` flag that was reset each iteration, so when the loop exhausted all phases without
success, the code fell through to gibmin with garbage data instead of returning failure.
The failure return is now unconditional after the loop completes without breaking via
`go to 83`.

**nlmin_L.f / nlfeasopt.f** -- Skip inequality constraints for species with near-zero
null-space participation (||q2(ispec,:)|| < 1e-12). These constraints had zero gradient
with respect to the optimization variables, producing a rank-deficient Jacobian that
caused SLSQP's internal NNLS solver to oscillate indefinitely. This is the primary fix
for the hang: it removes mathematically meaningless constraints that made the constraint
Jacobian singular.

Also includes pre-existing stability fixes: iteration limits in zeroin/zeroint (500 max),
hugoniot type declaration in PTfind, ndim < 0 guards in gibmin/nlmin_L, makefile updates
for Apple Silicon.

### Commit 2: Restore global state on nlfeas failure and guard BLAS calls

Files: nlfeas.f, petsub.f, svdsub.f, nform.f, newfrm.f, dfunc.f, dsfunc.f,
       dvfunc.f, myconstraint.f

**nlfeas.f -- Save/restore global state on combinatorial search failure.**
The combinatorial search in nlfeas (singles, pairs, triplets) calls sform repeatedly,
which overwrites global state in the /chem/ COMMON block: s, b, n1, q1, q2, nc, ncs,
nnull, nnulls, and in /acom/: absents, absent. When the search fails, all this state
was left corresponding to the last failed combination, not the original assemblage.
This corrupted the entire coordinate system (n = n1 + q2*nnew) for all subsequent
computation at that P-T point, producing thermodynamically inconsistent results or
crashes. The fix saves state before entering the combinatorial search and restores it
on failure. On success, the modified state (which describes the feasible assemblage
found) is kept.

**nlfeas.f -- Fix missing absent(kph) in triplet loop.** Pre-existing bug: the triplet
loop set absent(iph) and absent(jph) to false but forgot absent(kph), so the triplet
search was effectively only testing two-phase combinations.

**petsub.f -- Guard gibmin/writeout calls against nnull < 0.** Four code paths in petsub
could reach gibmin or writeout with negative nnull (over-determined system, no solution
possible). Added checks before label 84, and before gibmin calls inside the
spinlog/reslog blocks and the phase-rule-violation recovery. When nnull < 0, petsub
returns itersum = -1 (skip point) rather than attempting computation with invalid state.

**BLAS dimension guards in svdsub.f, nform.f, newfrm.f, dfunc.f, dsfunc.f, dvfunc.f,
myconstraint.f.** Apple Accelerate crashes (rather than silently returning) when dgemv
receives N=0 as a dimension parameter. Added guards around all dgemv/dgemm/dgesvd calls
that use nnull as a dimension, returning zero vectors when nnull <= 0. This prevents
crashes when NLOPT evaluates constraint functions during phase-addition testing with
fully determined systems (nnull = 0).

## Test Results

Full grid test: P = 0-140 GPa (15 points), T = 300-4500 K (17 temperatures), 255 P-T
points total. Completes with exit 0. Four points skipped at P=0 for T >= 3712 K
(physically reasonable: too many species spinodally unstable to span bulk composition).
All other 251 points computed successfully.

Regression test against master: P = 0-140 GPa, T = 300-2400 K. 135 data points
compared. 80% of values match to machine precision (< 1e-14 relative difference).
Maximum relative difference: 2.7e-5 (in cp at one point). Zero values differ by more
than 0.01%. Differences arise from the optimizer taking slightly different paths with
fewer constraints, but final thermodynamic results are indistinguishable.
