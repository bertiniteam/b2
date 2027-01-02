# ADR-0090: Recall returns what this build would compute

**Status:** Accepted
**Date:** 2026-12-23

## Context

A solve is recalled when its ask matches a recorded one.  The ask named the systems, settings and
seed, and nothing about the code, so after a fix to a tracker or an endgame the old, wrong
answers were still recalled, silently (#420).  Two promises were possible: that recall returns
what this build would have computed, or that it returns any valid answer to the question.

silviana chose the first.  The second would let runs that differ only in method share answers, but
needs a judgement, per setting, of what is question and what is method, and a rule for when a
recorded answer is good enough.

## Decision

- **Every ask carries `computed_by`: the release and `BehaviorNumber`**
  (`records/producer.hpp`), as `5.0.0/23`; the release is the `X.Y.Z` of `VERSION`, with no dev part
  (ADR-0101).  The release changes by itself.  The number is raised by hand in a
  commit that changes any result within a version.
- **A test is the reminder.**  `the_behavior_number_moves_with_the_behavior` compares step counts,
  cycle numbers and outcomes of a few solves with a committed file.  They run in fixed multiple
  precision, which rounds alike on every platform.
- **The path truncation threshold joins the settings text** (in b2cfgenc/5, not yet released).
  Two solves differing only in it were one ask.  TrackerConfig's tracking tolerance stays out: it
  is working state during a solve, and Tolerances, which it is set from, is in the text.

## Consequences

- Records from another version, or from before a behavior change, are never recalled.  They stay
  readable, and `retrack` still works on them: that asks for a computation, not an answer.
- **When the reference solves change, do not just replace the file.**  Either the change was
  unintended, or `BehaviorNumber` goes up in the same commit.
- The test sees only what those solves exercise.  A change that could alter results without
  moving them still needs the number raised; a needless raise costs only recomputation.
- A change of method, such as another predictor, is another ask.  #408, which adds method
  settings, is no longer waiting for this decision.
