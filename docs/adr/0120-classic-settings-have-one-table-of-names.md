# ADR-0120: Classic settings have one table of names, an unknown one is an error, and a solver writes its own

**Status:** Accepted
**Date:** 2026-12-30

## Context

A classic (Bertini 1) input file has a `CONFIG` section of settings, `name: value;`.  Bertini 2
reads it with one Boost.Spirit grammar per config struct (`io/parsing/settings_parsers/`), each
holding its own names as string literals, and each passing over every text that is not one of its
names (`*(char_ - all_names_)`).  So no code knew the whole list of names, and:

- a setting no grammar claimed was never seen: a misspelled name, or a Bertini 1 setting Bertini 2
  does not have, gave an ordinary solve with the default in its place, and nothing said so (#680);
- the writer of classic files could not be the parsers' inverse.  `System.to_classic_input()` wrote
  a `CONFIG` section from `ClassicWriteOptions`, fourteen names and values typed in twice (as the
  struct's defaults and as the Python binding's keyword defaults), which nothing kept equal to the
  configs a solve uses (#613).

Writing every config and reading it back also showed what else had gone unnoticed: the command
read the adaptive-precision settings and then derived them all from the homotopy, and read no
`precision` for a fixed-multiple solve at all; `odepredictor: 3`
read as Heun, though Bertini 1's 3 is Heun with Euler for the error estimate; and `starttime`,
`endgamebdry` and `targettime` went through a binary float, so `0.05` was not 1/20 (ADR-0100).

## Decision

1. **One table of classic names per config struct**, `classic::ClassicNames<Config>`
   (`io/classic_settings.hpp`, no Spirit in it): one `static constexpr char const*` per setting and
   `all`, the list of them.  The grammars take their names from it; the writers
   (`classic::WriteClassic`) write from it; `classic::ClassicSettingTypes` lists every type that has
   one, and `KnownClassicSettingNames()` is their union.
2. **An unknown name is an error.**  `classic::ClassicSettingsIn(config)` reads which settings a
   section gives and throws a `ParseError` naming every name no table has, each with the known
   names close to it (edit distance at most three tenths of the longer name), and naming text that
   is not a setting or lacks its `;`.  `ParameterHomotopy` and `UserHomotopy` say what to use
   instead.  The command runs it before anything is built or seeded, and so does
   `ApplyParsedConfigs`.  A *known* name that the solve at hand does not use (the other endgame's,
   sharpening's, regeneration's) is allowed, as in Bertini 1, where a file keeps the settings of
   other modes and changing one setting changes the mode; Bertini 1 itself only warns about an
   unknown name and proceeds, which has cost its users solves.
3. **A solver writes its own settings** (`classic::SolverToClassicConfig`, Python
   `solver.to_classic_config()`): every config of the solver, its tracker and its endgame through
   its table, and `tracktype`, `mptype` and `endgamenum` from the solver's kinds.  A system writes
   only itself (`System.to_classic_input()`, the `INPUT` body); a whole file
   (`classic::ClassicInputFile`, `bertini.classic.input_file(system, solver)`) puts the two
   together and adds the system's coefficient and degree bounds, which belong to the system, not
   to a solver.
4. **Values are text the parsers read back to them.**  A double in its fewest significant digits; a
   rational exactly when it has a finite decimal, else to 40 significant digits with a `%` comment
   giving the fraction (neither Bertini 1 nor the grammars read a fraction); both written plainly
   when the leading digit's power of ten is from -4 to 15, else as `1e-5`.
5. **The adaptive-precision settings a section gives replace the ones derived from the homotopy**
   (`classic::PutGivenSettings`); a given coefficient or degree bound derives `phi` and `psi` again,
   unless they are given too.  So does a fixed-multiple solve's `precision`, which is in bits in
   Bertini 1 and in decimal digits in b2: it is read as the fewest digits whose bits hold it
   (`DigitsForBits`, never lowering it) and written as the bits of those digits (`BitsForDigits`),
   which read back to the same digits.

## Consequences

- A test writes every config with every classic setting changed from its default, reads it back
  and writes it again (`classic_settings_test`), and every solver kind does the same through
  `ApplyParsedConfigs` (`solver_header_and_parsed_configs`); a static assertion holds every config
  the command parses to having a table.  A new classic setting goes into its config's table, its
  grammar (by the table's name) and its `WriteClassic`, or one of these fails.
- **Do not put a name literal back into a grammar, do not type settings into a writer, do not turn
  the unknown-name error into a warning, and do not refuse a known name for being unused here.**
  Do not write the coefficient and degree bounds from a solver: its are its homotopy's.
- `System.to_classic_input(**settings)` and `Slice`/`WitnessSet.to_classic_input(**settings)`
  raise a `TypeError` that names `bertini.classic.input_file`; `solver.to_classic_input(system)`
  raises an `AttributeError` naming it and `to_classic_config`.
- Applying the adaptive-precision settings and reading `odepredictor: 3` and the times exactly
  change what some input files compute, so `BehaviorNumber` moved to 16.
