# ADR-0123: The endgame can be off

**Status:** Accepted
**Date:** 2026-12-30

## Context

A sweep of a family moves the solutions of a generic member to each member of a line of values.  When the user knows that every endpoint is nonsingular, as one may between generic members, an endgame has nothing to do: it is the tool for paths that end at singular solutions, and it costs its samples, its refinements and its extrapolations on every path.  The decision to offer it off was taken in the parameter homotopy's design (its step 6), with the endgame made a setting first (ADR-0122) so that a third endgame is a value and not a type.

What the endgame off does at a singular endpoint was discussed and settled without monitoring: a condition-number watch on the last leg, and a failure code of its own, were proposed and withdrawn.  The rule is simple, with no analysis invented for it.  What justifies turning the endgame off is that the user knows every endpoint is nonsingular, and nothing else does: the solver does not check it.

Two neighbouring questions came up with it.  A solver whose `max_num_steps * max_step_size` cannot cover a tracking call it makes spends the whole budget on every path and then fails them all, which a step cap such as b2-real's makes easy to do.  And the user coordinates of an endpoint at infinity were meaningless numbers: dehomogenizing divides by a homogenizing coordinate that is zero, or nearly.

## Decision

**`Endgame::None`, the endgame off, is the third endgame** (`algorithm::Endgame::None`; Python `endgame='none'`; classic `endgamenum: 0`, b2's own value, Bertini 1 having 1 and 2; encoding `None`; record name `none`).  It is a class, `endgame::NoEndgame<PrecT>`, derived from `EndgameBase` like the others, compiled once for each tracker, with observers and a Python class of its own (`AMPNoEndgame`, `FixedDoubleNoEndgame`, `FixedMultipleNoEndgame`; observer modules `amp_none`, `double_none`, `multiple_none`).  It reads `EndgameConfig` and `SecurityConfig`.  It is justified only when the user knows that every endpoint is nonsingular, and its documents say so.  A run:

1. tracks from the boundary to the target time in one call to the tracker, at the tracking tolerance the solver gives the endgame leg (`newton_during_endgame`); a path the tracker truncates on its way to infinity ends with the tracker's code, which counts as infinite;
2. at security level 0 ends a path whose point is beyond the security `max_norm` as `SecurityMaxNormReached`, as the other endgames do;
3. takes Newton steps at the target time one at a time, at most `max_num_refinements`, each through the precision policy (so adaptive precision raises its precision when a linear solve fails) and each measured by `MeasureConvergence`, the test the other endgames pass: the change in the user's coordinates relative to the size of the point.  The first step under `final_tolerance` is success; otherwise the path ends as `FailedToConverge`.

It has no cycle number: the path's stays empty.  Its final and previous approximations are the last two Newton iterates, so the accuracy a path reports is that of its last step.

**A solve whose step budget cannot reach is refused when it starts.**  `tracking::IsStepBudgetInsufficient(stepping, distance)` is true when `max_num_steps * max_step_size < distance`, compared exactly as rationals.  The solver checks the tracking calls it makes itself: from the start time to the endgame boundary, and, with the endgame off, from the boundary to the target time.  It throws `InvalidArgument` (Python `ValueError`), naming the leg, the distance and the steps it needs, before any path starts.

**An endpoint at infinity has no user coordinates.**  `ZeroDimResult::HasEndpointInUserCoords(i)` is false for a path with no endpoint and for one whose ending is `Infinite`; `SolutionsUserCoords()` and `Path(i).SolutionUserCoords()` are then empty, and Python's `path.endpoint` is `None`.  The projective point stays in the internal coordinates (`path.endpoint_in_internal_coordinates`, the classic `main_data`); the classic `raw_solutions`, which writes user coordinates, leaves the path out.

**Measured** (2026-12-30, one thread per solve).  A sweep of the Kuramoto model's equilibria, n = 6 (62 finite solutions), 12 members, from one generic member with a parameter homotopy built once and `gamma='none'`: power series 6.68 s, the endgame off 0.91 s, 7.3 times faster (9.0 and 1.2 ms per path).  Against references refined by Newton at 60 digits on each member, the endgame off's endpoints are within 7.5e-12 of their size (power series within 7e-14), inside `final_tolerance` = 1e-11.  At the member nearest the one whose frequencies are all zero, two endpoints have condition number 2.7e8, singular by the condition number threshold of 1e8; with the endgame off those two paths failed Newton's test (`FailedToConverge`) and were not counted, while power series counted 62.  That is the rule at work: there the user did not know that every endpoint was nonsingular.  On systems whose only finite solutions are singular ((x-1)^2, (x-1)^3, a double root in two variables, Griewank-Osborn), in every precision and over several seeds, every path to a singular endpoint failed, within milliseconds, and none was counted as a solution: most reached t = 0 and failed Newton's test, and in fixed multiple precision on Griewank-Osborn the tracker gave some up near t = 0 (`MinStepSizeReached`).  There the endgame off also took more steps than power series (about 100 to 30 per path), so on a singular system it is not even faster.

## Consequences

- The only justification for the endgame off is the user's knowing that every endpoint is nonsingular.  Every document of it, from the docstrings to the tutorial, says so in those terms; do not describe it as faster, or as a choice of taste, without that condition.
- Do not give `NoEndgame` a condition-number watch, a slope test or a failure code of its own without a decision: what it does at a singular endpoint is the tracker's business.
- Do not give it a cycle number, and do not let Python's `None` mean it: a value left out must never turn the endgame off.  `endgame=None` raises a `TypeError`.
- A path to a singular endpoint must fail, gracefully, and never be counted as a solution (`the_endgame_can_be_none/a_singular_endpoint_fails_its_path_and_is_no_solution`).  That test pins the failure, not its code: the tracker may end such a path before Newton's test does.
- Its success test is the endgames' own (`MeasureConvergence` below `final_tolerance`); do not replace it with the corrector's step norm in internal coordinates, which is another measure.
- `IsStepBudgetInsufficient` can say only that a budget is insufficient: a product as large as the distance can still fall short when steps fail or shrink.  Do not add its opposite, and do not refuse at the time settings are set, when the times they go with may not be known yet.
- Do not dehomogenize a point at infinity for a user.  Whether to keep infinite endpoints at all in a large solve is a later decision (the parameter homotopy's laziness step).
- No numerical result of a solve that ran before changed, and `BehaviorNumber` did not move: power series and Cauchy compute what they did, the encoding of their configs is unchanged, and a refused solve would have failed every path.
