// python/zero_dim_double_export.cpp — DoublePrecisionTracker ZeroDim registrations.

#include "zero_dim_export.hpp"

namespace bertini{
    namespace python{

        void ExportZDDouble(){
            using TrackerT = bertini::tracking::DoublePrecisionTracker;
            // the start-system selector enum + factory are not tracker-specific; register them once,
            // here, and BEFORE the ZeroDim classes (whose 2nd constructor takes a StartSystemFactory).
            ExposeZeroDimResult<bertini::complex_dbl>("_ZeroDimResultDoublePrecision");
            ExportStartSystemEnum();
            ExportStartSystemFactory();
            ExportZeroDimSpecific<TrackerT>("ZeroDimSolverDoublePrecision");

            // the UserStartSystem is not tracker-specific; register it once, here.
            ExportUserStartSystem();
            ExportZeroDimUserHomotopy<TrackerT>("HomotopySolverDoublePrecision");
        }

}} // namespaces
