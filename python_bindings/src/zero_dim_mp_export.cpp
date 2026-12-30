// python/zero_dim_mp_export.cpp — MultiplePrecisionTracker ZeroDim registrations.

#include "zero_dim_export.hpp"

namespace bertini{
    namespace python{

        void ExportZDMP(){
            using TrackerT = bertini::tracking::MultiplePrecisionTracker;
            // the result of a fixed multiple precision solve and of an adaptive one are the same class
            ExposeZeroDimResult<bertini::complex_mp>("_ZeroDimResultMultiplePrecision");
            ExportZeroDimSpecific<TrackerT>("ZeroDimSolverFixedMultiplePrecision");
            ExportZeroDimUserHomotopy<TrackerT>("HomotopySolverFixedMultiplePrecision");
        }

}} // namespaces
