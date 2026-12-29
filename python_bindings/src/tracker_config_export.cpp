// python/tracker_config_export.cpp — config structs and enum registration for trackers.
// Separated from tracker_export.cpp so the config registration (cheap) compiles
// independently from the class_<TrackerT> instantiations (expensive).

#include "tracker_export.hpp"

namespace bertini{
    namespace python{

        using namespace bertini::tracking;

        void ExportConfigSettings()
        {
            enum_<Predictor>("Predictor")
                .value("Constant", Predictor::Constant)
                .value("Euler", Predictor::Euler)
                .value("Heun", Predictor::Heun)
                .value("RK4", Predictor::RK4)
                .value("HeunEuler", Predictor::HeunEuler)
                .value("RKNorsett34", Predictor::RKNorsett34)
                .value("RKF45", Predictor::RKF45)
                .value("RKCashKarp45", Predictor::RKCashKarp45)
                .value("RKDormandPrince56", Predictor::RKDormandPrince56)
                .value("RKVerner67", Predictor::RKVerner67)
                ;

            enum_<SuccessCode>("SuccessCode")
                .value("NeverStarted", SuccessCode::NeverStarted)
                .value("Success", SuccessCode::Success)
                .value("HigherPrecisionNecessary", SuccessCode::HigherPrecisionNecessary)
                .value("ReduceStepSize", SuccessCode::ReduceStepSize)
                .value("GoingToInfinity", SuccessCode::GoingToInfinity)
                .value("FailedToConverge", SuccessCode::FailedToConverge)
                .value("MatrixSolveFailure", SuccessCode::MatrixSolveFailure)
                .value("MatrixSolveFailureFirstPartOfPrediction", SuccessCode::MatrixSolveFailureFirstPartOfPrediction)
                .value("MaxNumStepsTaken", SuccessCode::MaxNumStepsTaken)
                .value("MaxPrecisionReached", SuccessCode::MaxPrecisionReached)
                .value("MinStepSizeReached", SuccessCode::MinStepSizeReached)
                .value("Failure", SuccessCode::Failure)
                .value("SingularStartPoint", SuccessCode::SingularStartPoint)
                .value("ExternallyTerminated", SuccessCode::ExternallyTerminated)
                .value("MinTrackTimeReached", SuccessCode::MinTrackTimeReached)
                .value("SecurityMaxNormReached", SuccessCode::SecurityMaxNormReached)
                .value("CycleNumTooHigh", SuccessCode::CycleNumTooHigh)
                .value("FailedToSelectPrecisionAndStepsize", SuccessCode::FailedToSelectPrecisionAndStepsize)
                .value("WallClockLimitReached", SuccessCode::WallClockLimitReached)
                .value("NumericalError", SuccessCode::NumericalError)
                .value("NotSelected", SuccessCode::NotSelected)
                ;

            // config classes live directly in the tracking module (the .config submodule was flattened away)

            class_<SteppingConfig, std::shared_ptr<SteppingConfig> >("SteppingConfig", init<>())
                .def(SteppingVisitor<double>())
                ;

            class_<NewtonConfig, std::shared_ptr<NewtonConfig> >("NewtonConfig", init<>())
                .def_readwrite("max_num_newton_iterations", &NewtonConfig::max_num_newton_iterations)
                .def_readwrite("min_num_newton_iterations", &NewtonConfig::min_num_newton_iterations)
                ;

            class_<TrackerConfig, std::shared_ptr<TrackerConfig> >("TrackerConfig",
                "The tracker's own settings: which predictor it takes steps with, how tightly it "
                "corrects onto the path, and how big a point has to get before it gives up.",
                init<>())
                .def_readwrite("predictor", &TrackerConfig::predictor,
                    "The ODE method used to predict the next point along the path.  RKF45 -- order 4 "
                    "with an embedded error estimate -- is the default; a lower-order choice is how a "
                    "path crossing is usually provoked.")
                .def_readwrite("tracking_tolerance", &TrackerConfig::tracking_tolerance,
                    "How tightly Newton must correct onto the path for a step to be accepted.  A solver "
                    "drives this per phase -- loose to the endgame boundary, tight through the endgame -- "
                    "so expect it to change under you during a solve.")
                .def_readwrite("path_truncation_threshold", &TrackerConfig::path_truncation_threshold,
                    "The tracker abandons a path once the largest coordinate of its dehomogenized point "
                    "exceeds this.  Distinct from the endgame's Security.max_norm and from "
                    "PostProcessingConfig.endpoint_finite_threshold, which ask the same question later.")
                ;

            class_<FixedPrecisionConfig, std::shared_ptr<FixedPrecisionConfig> >("FixedPrecisionConfig", init<>())
                .def(init<System const&>())
                .def_readwrite("precision", &FixedPrecisionConfig::precision,
                    "The number of digits to always work at.  For a double-precision tracker this is "
                    "DoublePrecision() (16) and cannot be changed; for a fixed-multiple tracker it is the "
                    "precision the whole solve runs at -- set it to choose a different fixed precision.  "
                    "A tracker keeps this in sync with its actual precision, so reading it tells you the "
                    "precision in effect.");

            class_<AdaptiveMultiplePrecisionConfig, std::shared_ptr<AdaptiveMultiplePrecisionConfig> >("AMPConfig", init<>())
                .def(init<System const&>())
                .def("set_amp_config_from", &AdaptiveMultiplePrecisionConfig::SetAMPConfigFrom)
                .def("set_error_bounds_from_degree_and_coefficient",
                     &AdaptiveMultiplePrecisionConfig::SetErrorBoundsFromDegreeAndCoefficient,
                     "Set jacobian_eval_error_bound and function_eval_error_bound from degree_bound "
                     "and coefficient_bound, by the polynomial recipe D*(D-1)*B and D*B.  Only a "
                     "polynomial system has a degree bound; for anything else, set the two error "
                     "bounds directly.")
                .def("set_bounds_from", &AdaptiveMultiplePrecisionConfig::SetBoundsFrom,
                     "Set the degree, coefficient and linear-solve bounds from a system.  Refuses "
                     "a system that is not polynomial, which has no degree bound.")
                .def_readwrite("coefficient_bound", &AdaptiveMultiplePrecisionConfig::coefficient_bound)
                .def_readwrite("degree_bound", &AdaptiveMultiplePrecisionConfig::degree_bound)
                .def_readwrite("linear_solve_error_bound",
                               &AdaptiveMultiplePrecisionConfig::linear_solve_error_bound)
                .def_readwrite("jacobian_eval_error_bound",
                               &AdaptiveMultiplePrecisionConfig::jacobian_eval_error_bound)
                .def_readwrite("function_eval_error_bound",
                               &AdaptiveMultiplePrecisionConfig::function_eval_error_bound)
                .def_readwrite("safety_digits_1", &AdaptiveMultiplePrecisionConfig::safety_digits_1)
                .def_readwrite("safety_digits_2", &AdaptiveMultiplePrecisionConfig::safety_digits_2)
                .def_readwrite("maximum_precision", &AdaptiveMultiplePrecisionConfig::maximum_precision)
                .def_readwrite("max_num_precision_decreases", &AdaptiveMultiplePrecisionConfig::max_num_precision_decreases)
                .def_readwrite("coefficient_bound", &AdaptiveMultiplePrecisionConfig::coefficient_bound)
                ;

            def("amp_config_from", &AMPConfigFrom, "make an AMPConfig from a System with generated settings for system-specific things, and default settings otherwise (such as safety digits).");
        }

}} // namespaces
