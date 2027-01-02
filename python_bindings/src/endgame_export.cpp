//This file is part of Bertini 2.
//
//python/endgame_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/endgame_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/endgame_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/endgame_export.cpp:  Coordinator — sets up the endgame submodule and
//  calls the per-tracker-family registration functions (defined in split files).
//  No heavy endgame/tracker headers needed here: only void functions are called by name.

namespace bertini{
    namespace python{

        // Forward declarations — defined in endgame_{config,double,mp,amp}_export.cpp.
        void ExportEndgameSettings();
        void ExportAMPPSEG();
        void ExportFDPSEG();
        void ExportFMPSEG();
        void ExportAMPCauchyEG();
        void ExportFDCauchyEG();
        void ExportFMCauchyEG();
        void ExportAMPNoEndgame();
        void ExportFDNoEndgame();
        void ExportFMNoEndgame();

        void ExportEndgames()
        {
            scope current_scope;
            std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
            new_submodule_name.append(".endgame");
            object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
            current_scope.attr("endgame") = new_submodule;

            scope new_submodule_scope = new_submodule;
            new_submodule_scope.attr("__doc__") = "Endgames and associated types and functions.  For tracking around singularities.";

            ExportEndgameSettings();

            ExportAMPPSEG();
            ExportFDPSEG();
            ExportFMPSEG();

            ExportAMPCauchyEG();
            ExportFDCauchyEG();
            ExportFMCauchyEG();
            ExportAMPNoEndgame();
            ExportFDNoEndgame();
            ExportFMNoEndgame();
        }

    }
}
