//This file is part of Bertini 2.
//
//python/endgame_export.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/endgame_export.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/endgame_export.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/endgame_export.hpp:  Header file for exposing endgames to python.

#pragma once

#include "python_common.hpp"
#include "configured_visitor.hpp"
#include "generic_observable.hpp"

#include <bertini2/endgames.hpp>
#include <boost/python/copy_const_reference.hpp>

namespace bertini{
    namespace python{

        using namespace bertini::tracking;

        /**
         Abstract Endgame class
         */
        template<typename EndgameT>
        class EndgameBaseVisitor: public def_visitor<EndgameBaseVisitor<EndgameT> >
        {
            friend class ::boost::python::def_visitor_access;

        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

        private:

            using BCT = typename TrackerTraits<typename EndgameT::TrackerType>::BaseComplexT;
            using BRT = typename TrackerTraits<typename EndgameT::TrackerType>::BaseRealT;
            using BaseEGT = typename EndgameT::BaseEGT;

            static
            SuccessCode WrapRun(EndgameT & self, Vec<BCT> const& s){
                return self.Run(s);
            }


            using unsigned_of_void = unsigned (BaseEGT::*)() const;
            static unsigned_of_void GetCycleNumberFn()
            {
                return &BaseEGT::CycleNumber;
            };

            template <typename T>
            static
            Vec<T> return_final_approximation(EndgameT const& self)
            {
                return self.template FinalApproximation<T>();
            }

            // Returned BY VALUE, like the final approximation above: the endgame owns its
            // approximation vectors and overwrites them on the next run, so handing Python a
            // reference into that storage would alias live endgame state (ADR-0051's
            // owned-copy doctrine for eigenpy-backed vectors).
            template <typename T>
            static
            Vec<T> return_previous_approximation(EndgameT const& self)
            {
                return self.template PreviousApproximation<T>();
            }

            // Free function rather than a member pointer, for the same reason CycleNumber
            // needs GetCycleNumberFn(): the accessor lives on the CRTP base, and naming it
            // through the derived endgame type keeps overload resolution unambiguous.
            static
            NumErrorT return_approximate_error(EndgameT const& self)
            {
                return self.ApproximateError();
            }


            // Free function rather than a member pointer, for the same reason CycleNumber
            // needs GetCycleNumberFn(): the accessor lives on the CRTP base, and naming it
            // through the derived endgame type keeps overload resolution unambiguous.
            static
            NumErrorT return_convergence_error(EndgameT const& self)
            {
                return self.ConvergenceError();
            }

        };// EndgameVisitor class



        /**
         Particulars for the PowerSeries endgame.
         */
        template<typename PowerSeriesT>
        class PowerSeriesVisitor: public def_visitor<PowerSeriesVisitor<PowerSeriesT> >
        {
            friend class ::boost::python::def_visitor_access;

        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

        private:

            using BCT = typename TrackerTraits<typename PowerSeriesT::TrackerType>::BaseComplexT;
            using BRT = typename TrackerTraits<typename PowerSeriesT::TrackerType>::BaseRealT;


        };// CauchyVisitor class




        /**
         Particulars for the Cauchy endgame.
         */
        template<typename CauchyT>
        class CauchyVisitor: public def_visitor<CauchyVisitor<CauchyT> >
        {
            friend class ::boost::python::def_visitor_access;

        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

        private:

            using BCT = typename TrackerTraits<typename CauchyT::TrackerType>::BaseComplexT;
            using BRT = typename TrackerTraits<typename CauchyT::TrackerType>::BaseRealT;


        };// CauchyVisitor class


        /**
         Particulars for the endgame that is off: its constructors.  It has no settings of its own.
         */
        template<typename NoEndgameT>
        class NoEndgameVisitor: public def_visitor<NoEndgameVisitor<NoEndgameT> >
        {
            friend class ::boost::python::def_visitor_access;

        public:
            template<class PyClass>
            void visit(PyClass& cl) const;
        };// NoEndgameVisitor class




        // Visitor body definitions — template member functions must be in the header
        // so each split TU can instantiate them for its own concrete type.

        template<typename EndgameT>
        template<class PyClass>
        void EndgameBaseVisitor<EndgameT>::visit(PyClass& cl) const
        {
            using TrackerT = typename EndgameT::TrackerType;
            using BCT = typename TrackerTraits<TrackerT>::BaseComplexT;

            cl
            // The same config surface a tracker and a solver carry -- get_config / set_config /
            // config_types, and with them the Python sugar (update, configure, get_settings).
            // The hand-written get_*_settings accessors below stay: they are what existing code
            // calls, and a caller who wants one config by name is well served by them.
            .def(ConfiguredVisitor<EndgameT>())

            .def("cycle_number", this->GetCycleNumberFn(),arg("self"),"Get the cycle number as currently computed")

            .def("get_endgame_settings",&EndgameT::EndgameSettings,return_internal_reference<>(),arg("self"),"Get the current non-specific endgame settings")
            .def("get_security_settings",&EndgameT::SecuritySettings,return_internal_reference<>(),arg("self"),"Get the 'security' settings for the endgame (path truncation near infinity)")

            .def("set_endgame_settings",&EndgameT::template Set<endgame::EndgameConfig>,(arg("self"),arg("settings")),"Set the values of non-specific endgame settings")
            .def("set_security_settings",&EndgameT::template Set<endgame::SecurityConfig>,(arg("self"),arg("settings")),"Set the values of security-level settings")

            .def("get_tracker", &EndgameT::GetTracker, return_internal_reference<>(),arg("self"),"Get the tracker used in this endgame.  This is the same tracker as you feed the endgame object when you make it.  This is a reference variable")
            .def("get_system",  &EndgameT::GetSystem,  return_internal_reference<>(),arg("self"),"Get the tracked system.  This is a reference to the internal system.")

            .def("latest_time", +[](EndgameT const& self) -> BCT { return self.LatestTime(); }, arg("self"),
                "The time of the endgame's most recent sample: how far the run has got toward the target time.")

            .def("final_approximation", &return_final_approximation<BCT>,arg("self"),"Get the current approximation of the root, in the ambient numeric type for the tracker being used")

            .def("previous_approximation", &return_previous_approximation<BCT>,arg("self"),
                "Get the second-most-recent approximation of the root, in the ambient numeric type for the tracker being used.  "
                "Together with final_approximation() this is the pair the endgame's own convergence test compares, so the two "
                "give you a second sample of the root at a KNOWN, coarser accuracy -- useful for judging how a quantity computed "
                "at the root (a Jacobian's singular values, say) behaves as the approximation improves.  Empty before a run.")

            .def("convergence_error", &return_convergence_error,arg("self"),
                 "The number the last convergence test compared with the final tolerance: how far apart the last two approximations are in the user's (dehomogenized) coordinates, relative to max(1, size of the latest).  Infinity before a run.")
            .def("approximate_error", &return_approximate_error,arg("self"),
                "Get the endgame's most recent accuracy estimate: the infinity norm of the difference between "
                "final_approximation() and previous_approximation(), in the internal (homogenized) coordinates.  Convergence is "
                "decided on convergence_error(), not on this.  Returns infinity when no approximation has been computed yet.")

            .def("run", &EndgameBaseVisitor::WrapRun,
                 (arg("self"), "start_point"),
                 "Run the endgame from the stored boundary time to the stored target time. "
                 "Call set_boundary_time() before running.")

            .def("set_boundary_time", &EndgameT::SetBoundaryTime,
                 (arg("self"), arg("t")),
                 "Set the time at which the endgame begins (authoritative, stored at the given precision).")
            .def("set_target_time", &EndgameT::SetTargetTime,
                 (arg("self"), arg("t")),
                 "Set the time the endgame tracks toward (default 0).")
            .def("boundary_time", &EndgameT::BoundaryTime,
                 return_value_policy<copy_const_reference>(), arg("self"),
                 "Get the stored endgame boundary time.")
            .def("target_time", &EndgameT::TargetTime,
                 return_value_policy<copy_const_reference>(), arg("self"),
                 "Get the stored target time.")

            .def(ObservableVisitor<EndgameT>())
            ;
        }


        template<typename EndgameT>
        template<class PyClass>
        void CauchyVisitor<EndgameT>::visit(PyClass& cl) const
        {
            using TrackerT = typename EndgameT::TrackerType;

            cl
            .def(init<TrackerT const&, endgame::CauchyConfig const&>((arg("self"),arg("tracker"),arg("cauchyconfig")))[with_custodian_and_ward<1, 2>()])
            .def(init<TrackerT const&, endgame::EndgameConfig const&>((arg("self"),arg("tracker"),arg("endgameconfig")))[with_custodian_and_ward<1, 2>()])
            .def(init<TrackerT const&, endgame::SecurityConfig const&>((arg("self"),arg("tracker"),arg("securityconfig")))[with_custodian_and_ward<1, 2>()])

            // flavor-config accessors, mirroring the generic get/set_endgame_settings on EndgameBaseVisitor.
            // Without these the CauchyConfig (max_cauchy_ratio, ...) is constructor-only -- unreachable
            // once the endgame is built (e.g. the one a HomotopySolver owns).  get returns a detached copy;
            // mutate it and hand it back through set.
            .def("get_cauchy_settings", &EndgameT::template Get<endgame::CauchyConfig>,
                 return_value_policy<copy_const_reference>(), arg("self"),
                 "Get a copy of the Cauchy-specific endgame settings (max_cauchy_ratio, etc.)")
            .def("set_cauchy_settings", &EndgameT::template Set<endgame::CauchyConfig>,
                 (arg("self"), arg("settings")),
                 "Set the Cauchy-specific endgame settings");
        }


        template<typename EndgameT>
        template<class PyClass>
        void PowerSeriesVisitor<EndgameT>::visit(PyClass& cl) const
        {
            using TrackerT = typename EndgameT::TrackerType;

            cl
            .def(init<TrackerT const&, endgame::PowerSeriesConfig const&>((arg("self"),arg("tracker"),arg("powerseriesconfig")))[with_custodian_and_ward<1, 2>()])
            .def(init<TrackerT const&, endgame::EndgameConfig const&>((arg("self"),arg("tracker"),arg("endgameconfig")))[with_custodian_and_ward<1, 2>()])
            .def(init<TrackerT const&, endgame::SecurityConfig const&>((arg("self"),arg("tracker"),arg("securityconfig")))[with_custodian_and_ward<1, 2>()])

            // flavor-config accessors, mirroring the generic get/set_endgame_settings on EndgameBaseVisitor.
            // Without these the PowerSeriesConfig (max_cycle_number, ...) is constructor-only -- unreachable
            // once the endgame is built (e.g. the one a HomotopySolver owns).  get returns a detached copy;
            // mutate it and hand it back through set.
            .def("get_powerseries_settings", &EndgameT::template Get<endgame::PowerSeriesConfig>,
                 return_value_policy<copy_const_reference>(), arg("self"),
                 "Get a copy of the power-series-specific endgame settings (max cycle number, etc.)")
            .def("set_powerseries_settings", &EndgameT::template Set<endgame::PowerSeriesConfig>,
                 (arg("self"), arg("settings")),
                 "Set the power-series-specific endgame settings");
        }


        template<typename EndgameT>
        template<class PyClass>
        void NoEndgameVisitor<EndgameT>::visit(PyClass& cl) const
        {
            using TrackerT = typename EndgameT::TrackerType;

            cl
            .def(init<TrackerT const&, endgame::EndgameConfig const&>((arg("self"),arg("tracker"),arg("endgameconfig")))[with_custodian_and_ward<1, 2>()])
            .def(init<TrackerT const&, endgame::SecurityConfig const&>((arg("self"),arg("tracker"),arg("securityconfig")))[with_custodian_and_ward<1, 2>()]);
        }


        // Prototypes for functions defined in the split .cpp files.

        void ExportEndgames();
        void ExportEndgameSettings();

        // per-tracker-family export functions (defined in endgame_{double,mp,amp}_export.cpp)
        void ExportAMPPSEG();
        void ExportFDPSEG();
        void ExportFMPSEG();

        void ExportAMPCauchyEG();
        void ExportFDCauchyEG();
        void ExportFMCauchyEG();

        void ExportAMPNoEndgame();
        void ExportFDNoEndgame();
        void ExportFMNoEndgame();


}}// re: namespaces
