# ADR-0122: The endgame is a setting, and a solver holds every setting it runs with

**Status:** Accepted
**Date:** 2026-12-30

## Context

The endgame was a template argument of the solvers: `HomotopySolver<Tracker, Endgame, System>` and `ZeroDimSolver<Tracker, Endgame, System>`.  Every endgame multiplied the solver classes.  The library instantiated six of each (three trackers by two endgames), the bindings bound twelve classes, and the command line chose among six through a switch over a runtime enum of its own (`blackbox::type::Endgame`) that mirrored the classic setting `endgamenum` (`classic::EndgameChoiceConfig`).  Two more endgames are coming, the endgame turned off and a spiral endgame, and a choice made by type cannot be changed for one solve (`solve(settings=...)`) nor for some paths and not others, which per-path settings are meant to allow.

A solver's settings had more than one way in.  The solver held its own; its tracker held stepping, Newton, the predictor, the truncation threshold and the precision config; its endgame held the endgame configs; and `GetTracker()` / `GetEndgame()` (Python `get_tracker()` / `get_endgame()`) handed both out, so a setting could be given to the solver or to its parts.  Python's settings calls reached the parts through those getters.  With the endgame held in a variant, a reference to the selected endgame dangles when another is selected, and a copy takes settings and observers without effect; b2-addons gave the endgame its security settings through `get_endgame()`, which b2-real relies on.  And the retrack of crossed paths raised the tracker's predictor, which then stayed for the next solve.

## Decision

**Which endgame finishes the paths is a setting, `ZeroDimConfig::endgame`** (`algorithm::Endgame`; Python `zero_dim.endgame`, `'powerseries'` or `'cauchy'`), with Bertini 1's name for it: `endgamenum`, 1 for power series (the default, ADR-0058) and 2 for Cauchy, read by the classic parser into the same field.  It is part of the config's identity: `ZeroDimConfig`'s canonical encoding carries `endgame=`.  The constructor keyword `endgame=` of Python's `ZeroDimSolver` and `HomotopySolver` sets it, and a solve's `settings=` may change it for that solve.  `DefaultSetup()` leaves it as it is, as it leaves the endgame's other settings.

**The solvers are templates on the tracker alone**: `HomotopySolver<Tracker, System>`, `ZeroDimSolver<Tracker, System>`; the library instantiates three of each and the bindings bind six classes.

**The solver holds the selected endgame in a `std::variant`**, `endgame::EndgameSelection<Tracker>` (one alternative per endgame), and reaches it with `std::visit` where it needs the concrete endgame: the per-path body that runs it (`ExecuteDuringEG`, one visit and a template over the endgame), attaching observers, and the records' settings text and ask.  There is no class in front of the variant that forwards the endgame's interface.

**A solver holds every setting it runs with, and hands out neither its tracker nor its endgame.**  Its configs are its own, the tracker's (`SteppingConfig`, `NewtonConfig`, `TrackerConfig`, the precision config) and every endgame's (`EndgameConfig`, `SecurityConfig`, `PowerSeriesConfig`, `CauchyConfig`), set with `Set` and read with `Get` (Python `set_config`, `get_config`, `update`, `set_settings`, `get_settings`).  `Set` gives the tracker and the selected endgame the configs they read, and selecting another endgame gives it the solver's settings for it.  `GetTracker`, `SetTracker`, `GetEndgame`, `get_tracker` and `get_endgame` are removed.  A tracker or an endgame made alone holds its own settings, and whoever made it keeps them.  Each solve begins by giving the tracker its tracking settings again, so what a retrack did to it does not reach the next solve (ADR-0071), and by removing any observer left on the solver's own tracker or endgame.

## Consequences

- Do not make the endgame a template argument of a solver again.  A new endgame is one more alternative of `EndgameSelection` and one more value of `algorithm::Endgame`, with its name in the encoding, the classic parser and the Python property; it adds no solver class.
- Do not put a forwarding class in front of the variant.  Code that needs the endgame visits it.
- Do not add a getter that hands out a solver's tracker or endgame, nor a second way to any of a solver's settings.  A setting a solve reads is a config of the solver.
- The refusal of observers attached to the solver's own tracker or endgame (ADR-0095) is gone with the getters: nobody can attach them.  Observers of a solve's paths are asked for with `ObservePaths` / `observe_paths`.
- Removed, with no aliases: `GetFromEndgame`, `SetToEndgame`, `SetEndgame`, `GetEndgame`, `GetTracker`, `SetTracker`, Python `get_endgame` and `get_tracker` on solvers, `classic::EndgameChoice`, `EndgameChoiceConfig`, `blackbox::type::Endgame`.  Code that configured a solver through its parts configures the solver.
- In the one table of classic names (ADR-0120), `endgamenum` is `ClassicNames<ZeroDimConfig>::endgame`, and a solver's classic settings (`SolverToClassicConfig`) are every setting it holds with a classic name, every endgame's among them, whichever is selected, as a Bertini 1 file keeps the settings of the endgame it does not use.  A classic section puts onto the solver's adaptive-precision settings only those it gives; one it does not give stays as the solver has it, auto unless given a number (ADR-0116).
- The config encoding `b2cfgenc/5` (unreleased) changed in place, so config digests of 5.0.0 development records changed; no numerical result changed, and `BehaviorNumber` did not move.
- Making the endgame a runtime choice did not shorten compiling much: the solver's own code is compiled once per tracker instead of once per tracker and endgame, but most of the time of the files that instantiate or bind a solver goes to code every one of them compiles anyway (Eigen, multiprecision arithmetic, the solver's inline members).  Endgame code is under 0.3% of what a binding file compiles.
