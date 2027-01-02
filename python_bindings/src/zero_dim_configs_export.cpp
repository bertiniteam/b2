// python/zero_dim_configs_export.cpp — ZeroDim config structs and metadata registration.
// Separated so the lightweight config/metadata registration compiles independently
// from the heavy class_<ZeroDimT> algorithm instantiations.

#include "zero_dim_export.hpp"
#include <algorithm>
#include <cctype>
#include <sstream>

namespace bertini{
    namespace python{

        namespace {

            /// The endgame a name says: 'powerseries', 'cauchy' or 'none', in any case, so that the
            /// records' spelling (PowerSeries, Cauchy) reads back.
            algorithm::Endgame EndgameNamed(std::string const& which)
            {
                std::string lower(which);
                std::transform(lower.begin(), lower.end(), lower.begin(),
                               [](unsigned char ch){ return static_cast<char>(std::tolower(ch)); });
                if (lower == "powerseries")
                    return algorithm::Endgame::PowerSeries;
                if (lower == "cauchy")
                    return algorithm::Endgame::Cauchy;
                if (lower == "none")
                    return algorithm::Endgame::None;
                throw InvalidArgument("the endgame is 'powerseries', 'cauchy' or 'none', not '" + which + "'");
            }

            /// The name Python reads an endgame by.
            std::string NameOfEndgame(algorithm::Endgame which)
            {
                switch (which)
                {
                    case algorithm::Endgame::PowerSeries: return "powerseries";
                    case algorithm::Endgame::Cauchy:      return "cauchy";
                    case algorithm::Endgame::None:        return "none";
                }
                throw InternalError("an endgame with no name");
            }

            /// A member that may be left empty, for Python: its value, or None.
            template<typename T>
            boost::python::object OptionalAsPython(std::optional<T> const& value)
            {
                return value ? boost::python::object(*value) : boost::python::object();
            }

            /// A member that may be left empty, from Python: None empties it.
            /// \param value What Python gave.
            /// \param member The member's name, for the refusal.
            /// \param wanted What the member takes, in words, for the refusal.
            template<typename T>
            std::optional<T> OptionalFromPython(boost::python::object const& value, char const* member, char const* wanted)
            {
                if (value.is_none())
                    return std::nullopt;
                boost::python::extract<T> as_wanted(value);
                if (!as_wanted.check())
                {
                    std::string const message = std::string(member) + " takes " + wanted + ", or None for none";
                    PyErr_SetString(PyExc_TypeError, message.c_str());
                    boost::python::throw_error_already_set();
                }
                return T(as_wanted());
            }

        } // unnamed namespace

        void ExportZDConfigs()
        {
            using namespace bertini::algorithm;

            enum_<RecallPolicy>("RecallPolicy",
                "Which recorded outcomes of an identical ask count as already answered when it is "
                "solved again.  A path record is reusable when the run that would reuse it asks no "
                "more of that path than the run that produced it: a completed path (success, "
                "divergence, a failure under settings that are part of the ask) always qualifies; an "
                "abandoned one -- stopped, or cut off by a wall-clock limit -- was ended for a reason "
                "kept out of the ask, so whether to reuse it is your call.  Nothing: track every path "
                "fresh (observers, benchmarking, re-verification).  Completed (the default): reuse "
                "completed paths, re-track abandoned ones -- except one cut off by a wall-clock limit "
                "no smaller than the current per-path limit, which is reused; an interrupted path is "
                "always re-tracked.  Everything: reuse every recorded outcome as recorded.")
                .value("Nothing", RecallPolicy::Nothing)
                .value("Completed", RecallPolicy::Completed)
                .value("Everything", RecallPolicy::Everything)
                ;

            class_<TolerancesConfig>("TolerancesConfig", init<>())
            .def_readwrite("newton_before_endgame", &TolerancesConfig::newton_before_endgame,
                "Tracking (Newton) tolerance used while tracking before the endgame begins. "
                "Tighten this if paths drift together or are missed.")
            .def_readwrite("newton_during_endgame", &TolerancesConfig::newton_during_endgame,
                "Tracking (Newton) tolerance used during the endgame.")
            ;

            class_<MidpathConfig>("MidpathConfig", init<>())
            .def_readwrite("same_point_tolerance", &MidpathConfig::same_point_tolerance,
                "Tolerance used by the midpath check to detect two paths that have crossed "
                "(become the same point) partway through tracking, which signals a need to retrack.")
            ;

            class_<AutoRetrackConfig>("AutoRetrackConfig", init<>())
            .def_readwrite("midpath_decrease_tolerance_factor", &AutoRetrackConfig::midpath_decrease_tolerance_factor,
                "Factor by which tracking tolerances are tightened when retracking after the midpath "
                "check detects a path crossing.")
            ;

            class_<SharpeningConfig>("SharpeningConfig", init<>())
            .def_readwrite("sharpendigits", &SharpeningConfig::sharpendigits,
                "How many digits should be correct after sharpening a solution.")
            .def_readwrite("function_residual_tolerance", &SharpeningConfig::function_residual_tolerance,
                "A function value is considered zero if its magnitude is smaller than this.")
            .def_readwrite("ratio_tolerance", &SharpeningConfig::ratio_tolerance,
                "A value is considered zero if the ratio of two different approximations is smaller than this.")
            ;

            class_<RegenerationConfig>("RegenerationConfig", init<>())
            .def_readwrite("remove_infinite_endpoints", &RegenerationConfig::remove_infinite_endpoints,
                "Whether endpoints found to be at infinity during regeneration start-point buildup "
                "are discarded. Set True if you are not interested in solutions at infinity.")
            .def_readwrite("higher_dimension_check", &RegenerationConfig::higher_dimension_check,
                "Whether to test for, and remove, points lying on higher-dimensional components during regeneration.")
            .def_readwrite("start_level", &RegenerationConfig::start_level,
                "The regeneration level at which to begin.")
            .def_readwrite("slice_newton_before_endgame", &RegenerationConfig::slice_newton_before_endgame,
                "Slice-moving tracking tolerance before the endgame (Bertini 1 SliceTolBeforeEG). "
                "Separate from TolerancesConfig.newton_before_endgame, which governs the main tracking.")
            .def_readwrite("slice_newton_during_endgame", &RegenerationConfig::slice_newton_during_endgame,
                "Slice-moving tracking tolerance during the endgame (Bertini 1 SliceTolDuringEG).")
            .def_readwrite("slice_final_tolerance", &RegenerationConfig::slice_final_tolerance,
                "Final tolerance to track the slice move to, using the endgame (Bertini 1 SliceFinalTol).")
            ;

            class_<PostProcessingConfig>("PostProcessingConfig", init<>())
            .def_readwrite("real_threshold", &PostProcessingConfig::real_threshold,
                "Bertini 1's ImagThreshold, made relative. A (dehomogenized) endpoint is classified real if the "
                "infinity norm of its coordinates' imaginary parts is at most this times max(1, size of the endpoint), "
                "the measure its accuracy is judged in. Default 1e-8.")
            .def_readwrite("endpoint_finite_threshold", &PostProcessingConfig::endpoint_finite_threshold,
                "Bertini 1's EndpointFiniteThreshold. An endpoint is classified at infinity if the "
                "infinity norm of its dehomogenized coordinates exceeds this value. Default 1e5.")
            .def_readwrite("same_point_tolerance_multiplier", &PostProcessingConfig::same_point_tolerance_multiplier,
                "Bertini 1's EndpointSameThreshold. A multiplier (>= 1) on final_tolerance: two "
                "endpoints are the same point (raising multiplicity) when the infinity norm of the "
                "difference of their dehomogenized coordinates is below "
                "final_tolerance * same_point_tolerance_multiplier, relative to max(1, size of the endpoints), or when a chain of such endpoints joins them. Default 10.")
            .def_readwrite("condition_number_threshold", &PostProcessingConfig::condition_number_threshold,
                "Bertini 1's CondNumThreshold. An endpoint is classified singular if it is the endpoint "
                "of multiple paths (multiplicity > 1), or if its spectral-norm condition-number estimate "
                "exceeds this value. Default 1e8.")
            ;

            // One ZeroDimConfig for every precision model -- the homotopy times are stored precision-free
            // (mpq_rational) and converted to the tracking type at use, so the config is no longer
            // templated on the complex type.  The times are real (the solve tracks the real t-axis);
            // they read as real_mp and are set from an exact rational or a real_mp, as
            // SteppingConfig's step sizes are.
            class_<ZeroDimConfig>("ZeroDimConfig", init<>())
            .add_property("endgame",
                +[](ZeroDimConfig const& c) -> std::string { return NameOfEndgame(c.endgame); },
                +[](ZeroDimConfig& c, std::string const& which) { c.endgame = EndgameNamed(which); },
                "Which endgame finishes each path, from the endgame boundary to the target time: "
                "'powerseries' (the default, as in Bertini 1), 'cauchy', or 'none', which tracks to the "
                "target time and sharpens the point there with Newton's method.  Use 'none' only when you "
                "know that every endpoint is nonsingular: that knowledge is the only thing that justifies "
                "it, and the solver does not check it.  A string: Python's None is not one of them.  Part "
                "of the run's identity.")
            .add_property("start_time",
                +[](ZeroDimConfig const& c) -> real_mp { return real_mp(c.start_time); },
                +[](ZeroDimConfig& c, object const& v) { c.start_time = ExactRationalFrom(v); },
                "The time value at which the homotopy starts (where the start solutions live).")
            .add_property("target_time",
                +[](ZeroDimConfig const& c) -> real_mp { return real_mp(c.target_time); },
                +[](ZeroDimConfig& c, object const& v) { c.target_time = ExactRationalFrom(v); },
                "The time value the homotopy tracks to (where the solutions of interest live).")
            .add_property("endgame_boundary",
                +[](ZeroDimConfig const& c) -> real_mp { return real_mp(c.endgame_boundary); },
                +[](ZeroDimConfig& c, object const& v) { c.endgame_boundary = ExactRationalFrom(v); },
                "The time value at which tracking stops and the endgame takes over.")
            .def_readwrite("initial_precision", &ZeroDimConfig::initial_precision,
                "The working precision (digits) each path starts at.  Read at the start of every path, "
                "so setting it on an existing solver takes effect on the next solve.  Part of the run's "
                "identity.")
            .def_readwrite("path_variable_name", &ZeroDimConfig::path_variable_name,
                "The name given to the homotopy's path variable.  Read when the solver BUILDS its "
                "homotopy, so set it on a config you hand to a constructor.  Setting it on a solver that "
                "already built one does not rename that homotopy's path variable -- the name is part of "
                "the run's identity, so the two would then disagree; build a new solver instead.  (If the "
                "name collides with one of your variables the solver mangles it to keep them apart, so "
                "the homotopy's actual path variable may differ from what you asked for.)")
            .def_readwrite("max_num_crossed_path_resolve_attempts", &ZeroDimConfig::max_num_crossed_path_resolve_attempts,
                "How many times to re-track crossed paths (with tightened settings) at the endgame "
                "boundary before giving up. 0 = detect and report only, do not re-track. Default 2.")
            .def_readwrite("num_threads", &ZeroDimConfig::num_threads,
                "Worker threads tracking paths, in a standalone solve and on each MPI rank. 0 (the default) "
                "= not set: the BERTINI_NUM_THREADS environment variable if set, else every CPU this process "
                "may run on. 1 = serial (no thread pool), N = N threads; a value set here wins over "
                "BERTINI_NUM_THREADS. Threading needs no MPI and no free-threaded Python: the heavy tracking "
                "runs in C++ with the GIL released.")
            .def_readwrite("max_solve_wall_clock_duration", &ZeroDimConfig::max_solve_wall_clock_duration,
                "Wall-clock budget for the WHOLE solve() call, in seconds; 0 (the default) means none.  "
                "Once it runs out no further path is started and any path in flight is abandoned "
                "between steps, and the solve reads exactly as if you had pressed Ctrl-C: "
                "result.was_stopped_early is True, abandoned paths read ExternallyTerminated, unstarted "
                "ones NeverStarted, and a later solve of the same ask re-tracks them.  The per-path "
                "budget is the finer tool (it guarantees progress path by path); this one is for "
                "thinking in terms of the whole call.  Not applied to the MPI solve.")
            ;

            class_<RecordsConfig>("RecordsConfig",
                "How a recording solver uses the records it finds: not what to compute, but what "
                "already-recorded work counts as done.  Its own config because the question is the "
                "same for every algorithm that records paths.  Transient: nothing here is part of a "
                "run's identity/digest.",
                init<>())
            .add_property("recall",
                +[](RecordsConfig const& c) { return c.recall; },
                +[](RecordsConfig& c, boost::python::object const& v) {
                    // a bool still works: True is the default policy, False tracks everything fresh
                    if (PyBool_Check(v.ptr()))
                        c.recall = boost::python::extract<bool>(v) ? RecallPolicy::Completed
                                                                   : RecallPolicy::Nothing;
                    else
                        c.recall = boost::python::extract<RecallPolicy>(v);
                },
                "Which recorded outcomes of an identical ask already in the records directory are used "
                "in place of tracking: a RecallPolicy (default RecallPolicy.Completed).  A bool is "
                "accepted too: True means Completed, False means Nothing -- force a fresh track even "
                "when the paths are recorded, e.g. to run path observers, benchmark the solve, or "
                "re-verify a run; the fresh track is still recorded.  No effect when nothing is "
                "recorded.")
            ;

            class_<SettingsDuringEndgame>("SettingsDuringEndgame",
                "What replaces the tracker's settings when a path reaches the endgame boundary, for the "
                "rest of that path.  A solver's stepping, Newton and tracker settings are for the whole "
                "path; a member given here replaces the same setting from the boundary on, and a member "
                "left None means \"as before the endgame\".  Each is a whole config.  In a settings dict "
                "its name is ``during_endgame``, and a member may be given as a dict of fields, which "
                "are then changed in a copy of the solver's own config of that name: "
                "``{'during_endgame': {'newton': {'max_num_newton_iterations': 3}}}``.  Its members are "
                "set under its name only: ``solver.set(predictor=...)`` is the tracker's predictor.  "
                "Part of the run's identity.",
                init<>())
            .add_property("stepping",
                +[](SettingsDuringEndgame const& c) { return OptionalAsPython(c.stepping); },
                +[](SettingsDuringEndgame& c, boost::python::object const& v)
                    { c.stepping = OptionalFromPython<tracking::SteppingConfig>(v, "stepping", "a SteppingConfig"); },
                "The stepping settings during the endgame: a SteppingConfig, or None (the default) for "
                "the ones the path tracked to the boundary with.")
            .add_property("newton",
                +[](SettingsDuringEndgame const& c) { return OptionalAsPython(c.newton); },
                +[](SettingsDuringEndgame& c, boost::python::object const& v)
                    { c.newton = OptionalFromPython<tracking::NewtonConfig>(v, "newton", "a NewtonConfig"); },
                "The Newton corrector's settings during the endgame: a NewtonConfig, or None (the "
                "default) for the ones the path tracked to the boundary with.")
            .add_property("predictor",
                +[](SettingsDuringEndgame const& c) { return OptionalAsPython(c.predictor); },
                +[](SettingsDuringEndgame& c, boost::python::object const& v)
                    { c.predictor = OptionalFromPython<tracking::Predictor>(v, "predictor", "a Predictor"); },
                "The predictor during the endgame: a Predictor, or None (the default) for the one the "
                "path reached the boundary with.")
            // its name in a settings dict, and its members are not among the fields set by name alone
            .setattr("_config_key", "during_endgame")
            .setattr("_fields_are_set_under_its_name_only", true)
            ;

            class_<SettingsForSomePaths>("_SettingsForSomePaths",
                "What ``solve(settings_per_path=...)`` is built on: the indices of some paths, and the "
                "configs they run with in place of the solver's.  A member left None is the solver's.",
                init<>())
            .add_property("paths",
                +[](SettingsForSomePaths const& some)
                {
                    boost::python::list paths;
                    for (auto const path : some.paths)
                        paths.append(path);
                    return paths;
                },
                +[](SettingsForSomePaths& some, boost::python::object const& paths)
                {
                    some.paths.clear();
                    for (boost::python::stl_input_iterator<std::size_t> path(paths), end; path != end; ++path)
                        some.paths.push_back(*path);
                },
                "The indices of the paths these settings are for.")
            .add_property("stepping",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.stepping); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.stepping = OptionalFromPython<tracking::SteppingConfig>(v, "stepping", "a SteppingConfig"); },
                "The stepping settings.")
            .add_property("newton",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.newton); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.newton = OptionalFromPython<tracking::NewtonConfig>(v, "newton", "a NewtonConfig"); },
                "The Newton corrector's settings.")
            .add_property("tracker",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.tracker); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.tracker = OptionalFromPython<tracking::TrackerConfig>(v, "tracker", "a TrackerConfig"); },
                "The tracker's own settings.")
            .add_property("tolerances",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.tolerances); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.tolerances = OptionalFromPython<TolerancesConfig>(v, "tolerances", "a TolerancesConfig"); },
                "The tracking tolerances before and during the endgame.")
            .add_property("during_endgame",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.during_endgame); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.during_endgame = OptionalFromPython<SettingsDuringEndgame>(v, "during_endgame", "a SettingsDuringEndgame"); },
                "What replaces the tracker's settings at the endgame boundary.")
            .add_property("endgame",
                +[](SettingsForSomePaths const& some)
                    { return some.endgame ? boost::python::object(NameOfEndgame(*some.endgame)) : boost::python::object(); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                {
                    auto const name = OptionalFromPython<std::string>(v, "endgame", "'powerseries', 'cauchy' or 'none'");
                    some.endgame = name ? std::optional<algorithm::Endgame>(EndgameNamed(*name)) : std::nullopt;
                },
                "Which endgame finishes these paths: 'powerseries', 'cauchy' or 'none'.")
            .add_property("endgame_config",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.endgame_config); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.endgame_config = OptionalFromPython<endgame::EndgameConfig>(v, "endgame_config", "an EndgameConfig"); },
                "The settings every endgame reads.")
            .add_property("security",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.security); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.security = OptionalFromPython<endgame::SecurityConfig>(v, "security", "a SecurityConfig"); },
                "The endgames' divergence bailout.")
            .add_property("power_series",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.power_series); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.power_series = OptionalFromPython<endgame::PowerSeriesConfig>(v, "power_series", "a PowerSeriesConfig"); },
                "The power-series endgame's settings.")
            .add_property("cauchy",
                +[](SettingsForSomePaths const& some) { return OptionalAsPython(some.cauchy); },
                +[](SettingsForSomePaths& some, boost::python::object const& v)
                    { some.cauchy = OptionalFromPython<endgame::CauchyConfig>(v, "cauchy", "a CauchyConfig"); },
                "The Cauchy endgame's settings.")
            ;

            // metadata types
            class_<AlgorithmMetaData>("AlgorithmMetaData",init<>())
            .def_readwrite("number_path_failures",&AlgorithmMetaData::number_path_failures)
            .def_readwrite("number_path_successes",&AlgorithmMetaData::number_path_successes)
            .def_readwrite("number_paths_tracked",&AlgorithmMetaData::number_paths_tracked)
            .def_readwrite("start_time",&AlgorithmMetaData::start_time)
            .def_readwrite("elapsed_time",&AlgorithmMetaData::elapsed_time)
            ;

            // a path's metadata, one class for each stage, and the path's that holds them
            ExposeTrackMetaData<complex_mp>("TrackMetaDataMultiPrec");
            ExposeTrackMetaData<complex_dbl>("TrackMetaDataDoublePrec");
            ExposeMidpathMetaData("MidpathMetaData");
            ExposeEndgameMetaData<complex_mp>("EndgameMetaDataMultiPrec");
            ExposeEndgameMetaData<complex_dbl>("EndgameMetaDataDoublePrec");
            ExposeEndpointMetaData("EndpointMetaData");
            ExposeSolutionMetaData("SolutionMetaData");
            ExposeZeroDimMetaData<complex_mp>("ZeroDimMetaDataMultiPrec");
            ExposeZeroDimMetaData<complex_dbl>("ZeroDimMetaDataDoublePrec");

            // Report from the path-crossing (midpath) check at the endgame boundary.
            class_<MidpathCheckReport>("MidpathCheckReport", init<>())
            .def_readonly("passed", &MidpathCheckReport::passed,
                "Did the final midpath check pass (no path crossings remained)?  False means one or "
                "more crossings were left unresolved and the affected solutions may be wrong.")
            .def_readonly("num_crossings_detected", &MidpathCheckReport::num_crossings_detected,
                "Number of crossed paths found on the FIRST check, before any re-tracking.")
            .def_readonly("num_resolve_attempts", &MidpathCheckReport::num_resolve_attempts,
                "How many re-track attempts were actually performed.")
            .add_property("crossed_path_indices",
                +[](MidpathCheckReport const& r){
                    boost::python::list out;
                    for (auto i : r.crossed_path_indices) out.append(i);
                    return out;
                },
                "Indices of the paths flagged as crossed on the first check.")
            ;

            // SolveReport: the end-of-solve diagnostic summary (a result's report).
            class_<SolveReport>("SolveReport", init<>())
            .def_readonly("num_paths_tracked", &SolveReport::num_paths_tracked,
                "Number of paths the solve was asked to track (the start-system / Bezout count, less the "
                "paths not selected).  Each is exactly one of: a finite endpoint, a nonsolution, infinite, failed.")
            .def_readonly("num_paths_not_selected", &SolveReport::num_paths_not_selected,
                "Number of paths the solve was told not to track (set_paths_to_track); they read "
                "SuccessCode.NotSelected and are in none of the other categories.")
            .def_readonly("num_finite_solutions", &SolveReport::num_finite_solutions,
                "Number of DISTINCT finite solutions (multiple roots counted once).")
            .def_readonly("num_finite_endpoints", &SolveReport::num_finite_endpoints,
                "Raw number of finite, successful endpoints (before collapsing multiplicities).")
            .def_readonly("num_infinite", &SolveReport::num_infinite,
                "Number of paths that ended at infinity, as many as len(result.paths.infinite) -- a result, not a failure.")
            .def_readonly("num_failed", &SolveReport::num_failed,
                "Number of paths the tracker could not resolve -- each one a possibly-missing solution.")
            .def_readonly("num_nonsolutions", &SolveReport::num_nonsolutions,
                "Number of paths that ended at a finite point that is not a solution of the target system, "
                "as a squared-up over-determined system has.")
            .def_readonly("num_singular", &SolveReport::num_singular,
                "Number of DISTINCT finite solutions flagged singular (multiple or ill-conditioned), "
                "as many as len(result.solutions.singular).")
            .def_readonly("num_real", &SolveReport::num_real,
                "Number of DISTINCT finite solutions flagged real, as many as len(result.solutions.real).")
            .def_readonly("max_condition_number", &SolveReport::max_condition_number,
                "Largest condition number among the finite solutions.")
            .def_readonly("max_precision_used", &SolveReport::max_precision_used,
                "Highest working precision (digits) any path needed.")
            .def_readonly("midpath", &SolveReport::midpath,
                "The MidpathCheckReport from the path-crossing check.")
            .def_readonly("is_complete", &SolveReport::is_complete,
                "Whether every path was run and none failed, and no crossing was left unresolved: what "
                "result.is_complete says.  A path at infinity and a nonsolution do not count against it; "
                "a failed path, a path never started, a path not selected and an unresolved crossing do.")
            .add_property("failures_by_reason",
                +[](SolveReport const& r){
                    boost::python::dict out;
                    for (auto const& kv : r.failures_by_reason) out[kv.first] = kv.second;
                    return out;
                },
                "Dict {SuccessCode: count} of how the failed paths ended.")
            .add_property("numerical_errors",
                +[](SolveReport const& r){
                    boost::python::dict out;
                    for (auto const& kv : r.numerical_errors) out[kv.first] = kv.second;
                    return out;
                },
                "Dict {message: count} of the numerical errors that ended paths.")
            .def("__str__",  +[](SolveReport const& r){ std::ostringstream s; s << r; return s.str(); })
            .def("__repr__", +[](SolveReport const& r){ std::ostringstream s; s << r; return s.str(); })
            ;
        }

}} // namespaces
