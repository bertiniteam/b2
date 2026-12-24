//This file is part of Bertini 2.
//
//src/parallel/initialize_finalize.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/parallel/initialize_finalize.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/parallel/initialize_finalize.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
\file src/parallel/initialize_finalize.cpp

\brief Provides the free initialization and finalization routines for Bertini2.
*/



#include "bertini2/parallel/initialize_finalize.hpp"
#include "bertini2/parallel/process_group.hpp"


namespace bertini{

    namespace parallel{

        namespace {
            StartStopFn initialize_hook = nullptr;
            StartStopFn finalize_hook = nullptr;
        }

        void SetInitializeFinalize(StartStopFn initialize, StartStopFn finalize)
        {
            initialize_hook = initialize;
            finalize_hook = finalize;
        }

        void Initialize()
        {
            if (initialize_hook)
                initialize_hook();
        }

        void Finalize()
        {
            if (finalize_hook)
                finalize_hook();
        }

        int Rank() { return World().Rank(); }
        int Size() { return World().Size(); }
        bool IsManager() { return Rank() == 0; }
        bool IsWorker()  { return Rank() != 0; }

    } // namespace parallel

    namespace serial{
        void Initialize()
        {
            // Splash screen only on rank 0 — guard handles both serial and parallel builds.
            if (parallel::IsManager())
            {
                std::cout << "\n\n\n" << SplashScreen() << "\n\n\n";
                std::cout << "\n\n" << DependencyVersions() << "\n\n";
            }

            logging::Logging::Init();
        }

        void Finalize()
        {

        }
    }

}
