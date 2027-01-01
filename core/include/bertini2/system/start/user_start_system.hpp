//This file is part of Bertini 2.
//
//bertini2/system/start/user_start_system.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/system/start/user_start_system.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/system/start/user_start_system.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/start/user_start_system.hpp

\brief Defines the start system of points the caller gives.

the user provided start system is merely their system, evaluated at the start time.
*/

#pragma once

#include "bertini2/system/start_base.hpp"
#include "bertini2/system/start/utility.hpp"
#include "bertini2/common/config.hpp"

// these next two blobs solve a problem of private-ness.
// see https://stackoverflow.com/questions/4112075/trouble-overriding-save-construct-data-when-serializing-a-pointer-to-a-class-wit

// forward declare the UserStartSystem start system
namespace bertini{ namespace start_system{
    class UserStartSystem;
}}

// forward declare the function, so we can friend it below.
namespace boost { namespace serialization {
/// \cond USER_SERIALIZATION
template<class Archive>
inline void save_construct_data(Archive & ar, const bertini::start_system::UserStartSystem * t, const unsigned int file_version);
/// \endcond
}}
// end nonsense for friends.  so lonely, but c++ friends don't solve the irl problem at all.

namespace bertini
{
    namespace start_system{


        /**
        \brief The user-provided start system for Numerical Algebraic Geometry


        */
        class UserStartSystem : public StartSystem
        {
        public:
            UserStartSystem() = delete; // deleted: a UserStartSystem is made from the System its points are given for
            virtual ~UserStartSystem() = default;

            /**
             Constructor for making a user-provided start system from another.
            */
            UserStartSystem(System const& s, SampCont<complex_dbl> const& solns);
            /// \brief Construct a user-provided start system from a system and its multiprecision solutions.
            UserStartSystem(System const& s, SampCont<complex_mp> const& solns);



            /**
            Get the number of start points for this start system.
            */
            unsigned long long NumStartPoints() const override;

            /**
            \brief A digest of the given start points: their exact values in order, at the
            precision they were given in.

            \return The SHA-256 digest, as hex, of the points' exact encoding.
            */
            std::string GivenStartIdentity() const override;

            /// \brief Whether the points were given in double precision.
            /// \return True for points given as doubles, false for multiprecision points.
            bool IsGivenInDouble() const { return solns_in_dbl_; }

            /// \brief The points as they were given in double precision.
            /// \return The points; empty when they were given as multiprecision numbers.
            SampCont<complex_dbl> const& PointsGivenInDouble() const { return std::get<0>(solns_); }

            /// \brief The points as they were given as multiprecision numbers, each at its own precision.
            /// \return The points; empty when they were given in double precision.
            SampCont<complex_mp> const& PointsGivenInMultiplePrecision() const { return std::get<1>(solns_); }

            UserStartSystem& operator*=(Nd const& n) = delete;

            UserStartSystem& operator+=(System const& sys) = delete;

        private:

            /**
            Get the ith start point, in double precision.

            Called by the base StartSystem's StartPoint(index) method.
            */
            Vec<complex_dbl> GenerateStartPoint(complex_dbl,unsigned long long index) const override;

            /**
            Get the ith start point, in current default precision.

            Called by the base StartSystem's StartPoint(index) method.
            */
            Vec<complex_mp> GenerateStartPoint(complex_mp,unsigned long long index) const override;


            friend class boost::serialization::access;
            template<class Archive> friend void boost::serialization::save_construct_data(Archive & ar, const UserStartSystem * t, const unsigned int file_version);

            template <typename Archive>
            void serialize(Archive& ar, const unsigned /*version*/) {
                ar & boost::serialization::base_object<StartSystem>(*this);
            }

            bertini::System user_system_;   ///< The system the points are given for: a copy, which shares the expression graph and the compiled program, so that a UserStartSystem read from an archive owns what it was read with.
            std::tuple<SampCont<complex_dbl>, SampCont<complex_mp>> solns_;
            bool solns_in_dbl_;
        };
    }
}

namespace boost { namespace serialization {
/// \cond USER_SERIALIZATION
template<class Archive>
inline void save_construct_data(
    Archive & ar, const bertini::start_system::UserStartSystem * t, const unsigned int /*file_version*/
){
    // save data required to construct instance
    ar << t->user_system_;
    ar << t->solns_in_dbl_;

    ar << std::get<0>(t->solns_);
    ar << std::get<1>(t->solns_);

}

template<class Archive>
inline void load_construct_data(
    Archive & ar, bertini::start_system::UserStartSystem * t, const unsigned int /*file_version*/
){
    // retrieve data from archive required to construct new instance
    bertini::System sys;
    ar >> sys;

    bool solns_in_dbl;
    ar >> solns_in_dbl;

    // both containers are saved, the double one first, so both are read, in that order
    bertini::SampCont<bertini::complex_dbl> solns_dbl;
    bertini::SampCont<bertini::complex_mp> solns_mp;
    ar >> solns_dbl;
    ar >> solns_mp;
    if (solns_in_dbl)
        ::new(t)bertini::start_system::UserStartSystem(sys, solns_dbl);
    else
        ::new(t)bertini::start_system::UserStartSystem(sys, solns_mp);
}
/// \endcond
}}
