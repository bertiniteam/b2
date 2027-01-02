// python/zero_dim_amp_export.cpp — AMPTracker ZeroDim registrations.

#include "zero_dim_export.hpp"

namespace bertini{
    namespace python{

        void ExportZDAMP(){
            using TrackerT = bertini::tracking::AMPTracker;
            ExportZeroDimSpecific<TrackerT>("ZeroDimSolverAdaptivePrecision");
            ExportZeroDimUserHomotopy<TrackerT>("HomotopySolverAdaptivePrecision");
        }

}} // namespaces
