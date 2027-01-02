//This file is part of Bertini 2.
//
//system.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//system.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with system.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/system.hpp

\brief Provides the bertini::System class.
*/

#ifndef BERTINI_SYSTEM_HPP
#define BERTINI_SYSTEM_HPP

#include <assert.h>
#include <optional>
#include <vector>
#include <set>
#include <string>


#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/serialization/export.hpp>
#include <boost/serialization/shared_ptr.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/serialization/deque.hpp>
#include <boost/serialization/std_variant.hpp>
#include <boost/type_index.hpp>

#include "bertini2/mpfr_complex.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/mpfr_extensions.hpp"
#include "bertini2/eigen_extensions.hpp"


#include "bertini2/detail/sha256.hpp"
#include "bertini2/function_tree.hpp"
#include "bertini2/function_tree/reintern.hpp"
#include "bertini2/function_tree/canonical_decoding.hpp"
#include "bertini2/system/patch.hpp"
#include "bertini2/system/parameter_values.hpp"
#include "bertini2/system/gamma.hpp"

#include "bertini2/system/straight_line_program.hpp"
#include "bertini2/system/blocks/block.hpp"

#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/iostreams/stream_buffer.hpp>
#include <boost/iostreams/stream.hpp>
#include <boost/iostreams/device/back_inserter.hpp>

namespace bertini {

    // (included above) so the evaluation blocks can see them.

    namespace node { struct EncodingContext; }  // function_tree/canonical_encoding.hpp (ADR-0042)

    class ParameterHomotopy;  // system/parameter_homotopy.hpp
    class Slice;  // system/slice.hpp -- a thin wrapper over a LinearFormsBlock; System::LinearFormsAsSlices()
                  // recovers them from a slice-derived system without binding the block variant.

    /**
    \brief A matrix of expression-tree nodes (the *symbolic* Jacobian), stored row-major.

    Unlike the numeric `Mat<T>` Jacobian, this carries the partial-derivative expressions
    themselves (one `Node` per entry).  `entries` has `rows*cols` elements in row-major order
    (`entries[i*cols + j]` is row i, column j).  See `SymbolicJacobian`.
    */
    struct NodeMatrix
    {
        std::vector<std::shared_ptr<node::Node>> entries; ///< row-major, length rows*cols
        size_t rows = 0; ///< the number of rows (functions)
        size_t cols = 0; ///< the number of columns (variables)
    };

    /**
    \brief The symbolic Jacobian of a list of functions w.r.t. a list of variables.

    `J[i,j] = functions[i]` differentiated with respect to `variables[j]`, as an expression
    tree (via `Node::Differentiate`).  No numeric evaluation occurs.  Returned row-major.
    */
    NodeMatrix SymbolicJacobian(std::vector<std::shared_ptr<node::Node>> const& functions,
                                VariableGroup const& variables);

    /**
    \brief The fundamental polynomial system class for Bertini2.

     The fundamental polynomial system class for Bertini2.

     Other System types are derived from this, but this class is not abstract.
     */
    class System{

    public:
        // a few local using statements to reduce typing etc.
        using NE = std::shared_ptr<node::NamedExpression>;  ///< Shorthand for a shared pointer to a named expression (a function of the system).
        using Var = std::shared_ptr<node::Variable>;  ///< Shorthand for a shared pointer to a variable node.
        using Nd = std::shared_ptr<node::Node>;  ///< Shorthand for a shared pointer to a generic expression-tree node.

        /**
        \brief The default constructor for a system.
        */
        System() : have_path_variable_(false), is_patched_(false), is_differentiated_(false), have_ordering_(false)
        {}

        /**
        \brief Construct a system from a list of functions.

        The functions are added to the system, the variables appearing in them are
        automatically discovered (see node::GatherVariables), and those variables are
        placed into a single affine variable group (ordered alphabetically by name).
        This is a convenience for programmatically building a system without having to
        assemble the variable group by hand.

        \param functions The functions which define the system.
        */
        explicit
        System(std::vector<Nd> const& functions);

        /**
        \brief The copy operator, creates a system from a string using the Bertini parser for Bertini classic syntax.
        */
        explicit
        System(std::string const& input);

        /**
        \brief The copy operator
        */
        System(System const& other);

        /**
        \brief The move copy operator
        */
        System(System && other) : System()
        {
            swap(*this, other);
        }

        /**
        \brief The assignment operator
        */
        System& operator=(const System & other);

        /**
        \brief The move assignment operator
        */
        System& operator=(System && other) = default;

        /**
        The free swap function for systems.
        */
        friend void swap(System & a, System & b);

        // There is deliberately NO way to set a precision on a System, and nothing to fan out.
        // Every evaluable type -- each block, the patch, the SLP -- self-aligns to the precision
        // of the point it is handed, under SyncPrecision.  See ADR-0057.

        // There is deliberately NO precision() accessor.  A System carries no precision of its
        // own: evaluation happens at the precision of the point it is handed, and the objects
        // that actually hold multiprecision values -- each block's working coefficients, the
        // patch, the SLP's memory -- each keep their own "materialized at" tag and short-circuit
        // when already there.  A System-level copy was a duplicate of those, and exposing it
        // invited callers to read it, compute a target, and hand it back, which is exactly the
        // hand-alignment ADR-0057 removes.

        /**
         \brief Compute and internally store the symbolic Jacobian of the system.
        */
        void Differentiate() const;

        /**
         \brief The symbolic Jacobian of the system, as a matrix of expression-tree nodes.

         \param usercoordinates  When true (the default), differentiate the functions *as the
         user authored them* with respect to the user-declared variables -- the natural
         (pre-homogenization) functions and the affine / projective variable groups.  The
         solver-added homogenizing variables never appear, and patch rows are omitted.  When
         false, differentiate the functions *as currently stored* (possibly homogenized) with
         respect to the full internal variable ordering (homogenizing variables included), and
         append the patch's Jacobian rows when the system is patched.

         This is purely symbolic -- it builds expression trees, it does not evaluate.  For a
         homogenized system the user-coordinate Jacobian relies on the natural functions stashed
         at homogenization time (see `pre_homogenization_functions_`).

         \return A `NodeMatrix` (row-major).
        */
        NodeMatrix SymbolicJacobian(bool usercoordinates = true) const;


        /**
         \brief Evaluate the system using the previously set variable (and time) values, in place.

        It is up to YOU to ensure that the system's variables (and path variable) has been set prior to this function call.

        \param function_values The vector to write the function values into.
        */
        template<typename T>
        void EvalInPlace(Vec<T> & function_values) const
        {

            if (function_values.size() != static_cast<Eigen::Index>(NumTotalFunctions()))
            {
                std::stringstream ss;
                ss << "trying to evaluate system in-place, but number length of vector into which to write the values (" << function_values.size() << ") doesn't match number of system user-defined functions plus patches ( " << NumNaturalFunctions() << "+" << NumPatches() << ") = " << NumTotalFunctions() << ").  Use System.NumTotalFunctions() to make the container for in-place evaluation";
                throw InvalidArgument(ss.str());
            }

            if (!is_differentiated_)
                Differentiate();   // syncs + (for the polynomial block) compiles the SLP

            RequireStagedPoint<T>();
            AtStagedPrecision<T>([&]{
                EvalBlocksInPlace<T>(function_values);
                if (IsPatched())
                    patch_.EvalInPlace(function_values,
                                       std::get<Vec<T> >(current_variable_values_));
                CoerceBlockOutputPrecision(function_values);
            });
        }





        /**
         \brief Evaluate the system using the previously set variable (and time) values, creating vector of function values.

         It is up to YOU to ensure that the system's variables (and path variable) has been set prior to this function call.

         \return The function values of the system
         */
        template<typename T>
        Vec<T> Eval() const
        {
            Vec<T> function_values(NumTotalFunctions()); // create vector with correct number of entries.
            EvalInPlace(function_values);

            return function_values;
        }




        /**
         \brief Evaluate the system, provided the system has no path variable defined, in place.

         Causes the current variable values to be set in the system.  Resets the function tree's stored numbers.


         \throws std::runtime_error, if a path variable IS defined, but you didn't pass it a value.  Also throws if the number of variables doesn't match.
         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
         \param function_values The vector to write the function values into.
         \param variable_values The values of the variables, for the evaluation.
         */
        template<typename T, typename Derived>
        void EvalInPlace(Vec<T>& function_values, const Eigen::MatrixBase<Derived>& variable_values) const
        {
            static_assert(std::is_same<typename Derived::Scalar,T>::value,"scalar types must match");

            if (variable_values.size()!=static_cast<Eigen::Index>(NumVariables()))
            {
                std::stringstream ss;
                ss << "trying to evaluate system, but number of input variables (" << variable_values.size() << ") doesn't match number of system variables (" << NumVariables() << ").";
                throw InvalidArgument(ss.str());
            }
            if (have_path_variable_)
                throw InvalidOperation("not using a time value for evaluation of system, but path variable IS defined.");

            SetVariables(variable_values.eval());
            EvalInPlace(function_values);
        }




        /**
        \brief Evaluate the system, provided the system has no path variable defined.

        Causes the current variable values to be set in the system.  Resets the function tree's stored numbers.


        \throws std::runtime_error, if a path variable IS defined, but you didn't pass it a value.  Also throws if the number of variables doesn't match.
        \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
        \param variable_values The values of the variables, for the evaluation.
        */
        template<typename Derived>
        typename Derived::PlainObject Eval(const Eigen::MatrixBase<Derived>& variable_values) const
        {
            typedef typename Derived::Scalar T;

            Vec<T> function_values(NumTotalFunctions()); // create vector with correct number of entries.
            EvalInPlace(function_values, variable_values);
            return function_values;

        }

        /**
        \brief Evaluate the system at the given variable values (no path variable defined).

        \tparam T The number type for evaluation (e.g. complex_dbl or complex_mp).
        \param variable_values The values of the variables, for the evaluation.
        \return The vector of function values.
        */
        template<typename T>
        Vec<T> Eval(const Vec<T> & variable_values) const
        {
            Vec<T> function_values(NumTotalFunctions()); // create vector with correct number of entries.
            EvalInPlace(function_values, variable_values);
            return function_values;
        }





        /**
         Evaluate the system, provided a path variable is defined for the system, in place.

         \throws std::runtime_error, if a path variable is NOT defined, and you passed it a value.  Also throws if the number of variables doesn't match.
         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

         \param function_values The vector to write the function values into.
         \param variable_values The values of the variables, for the evaluation.
         \param path_variable_value The current value of the path variable.

         \todo The Eval() function for systems has the unfortunate side effect of resetting constant functions.  Modify the System class so that only certain parts of the tree get reset.
         */
        template<typename Derived, typename T>
        void EvalInPlace(Vec<T> & function_values, const Eigen::MatrixBase<Derived>& variable_values, const T & path_variable_value) const
        {
            static_assert(std::is_same<typename Derived::Scalar, T>::value, "scalar types must be the same");

            if (variable_values.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("trying to evaluate system, but number of variables doesn't match.");
            if (!have_path_variable_)
                throw InvalidOperation("trying to use a time value for evaluation of system, but no path variable defined.");

            SetVariables(variable_values.eval());
            SetPathVariable(path_variable_value);


            EvalInPlace(function_values);
        }









        /**
         Evaluate the system, provided a path variable is defined for the system.

         \throws std::runtime_error, if a path variable is NOT defined, and you passed it a value.  Also throws if the number of variables doesn't match.
         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

         \param variable_values The values of the variables, for the evaluation.
         \param path_variable_value The current value of the path variable.

         \todo The Eval() function for systems has the unfortunate side effect of resetting constant functions.  Modify the System class so that only certain parts of the tree get reset.
         */
        template<typename Derived, typename T>
        Vec<T> Eval(const Eigen::MatrixBase<Derived>& variable_values, const T & path_variable_value) const
        {
            Vec<T> function_values(NumTotalFunctions()); // create vector with correct number of entries.
            EvalInPlace(function_values, variable_values, path_variable_value);
            return function_values;
        }


        /**
        \brief Evaluate the system at the given variable values and path-variable value.

        \tparam T The number type for evaluation (e.g. complex_dbl or complex_mp).
        \param variable_values The values of the variables, for the evaluation.
        \param path_variable_value The current value of the path variable.
        \return The vector of function values.
        */
        template<typename T>
        Vec<T> Eval(const Vec<T> & variable_values, const T & path_variable_value) const
        {
            Vec<T> function_values(NumTotalFunctions()); // create vector with correct number of entries.
            EvalInPlace(function_values, variable_values, path_variable_value);
            return function_values;
        }



        /**
         \brief Evaluate the Jacobian matrix of the system, using the previous space and time values, in place.

        \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

        This is analogous to J = sys.JacobianInPlace();

        The input matrix must have the correct size already
        */
        template <typename T>
        void JacobianInPlace(Mat<T> & J) const
        {


            if(J.rows() != static_cast<Eigen::Index>(NumTotalFunctions()) || J.cols() != static_cast<Eigen::Index>(NumVariables()))
            {
                throw InvalidArgument("trying to evaluate jacobian of system in place, but input J doesn't have right number of columns or rows");
            }

            if (!is_differentiated_)
                Differentiate();

            RequireStagedPoint<T>();
            AtStagedPrecision<T>([&]{
                JacobianBlocksInPlace<T>(J);
                if (IsPatched())
                    patch_.JacobianInPlace(J, std::get<Vec<T> >(current_variable_values_));
                CoerceBlockOutputPrecision(J);
            });
        }








        /**
        Evaluate the Jacobian matrix of the system, using the previous space and time values.

        \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
        */
        template<typename T>
        Mat<T> Jacobian() const
        {

            Mat<T> J(NumTotalFunctions(), NumVariables());
            JacobianInPlace(J);

            return J;
        }




        /**
         Evaluate the Jacobian matrix of the system, provided the system has no path variable defined.

         \throws std::runtime_error, if a path variable IS defined, but you didn't pass it a value.  Also throws if the number of variables doesn't match.
         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

         \param J The matrix to write the Jacobian into.
         \param variable_values The values of the variables, for the evaluation.
         */
        template<typename T>
        void JacobianInPlace(Mat<T> & J, const Vec<T> &  variable_values) const
        {

            if (variable_values.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("trying to evaluate jacobian, but number of variables doesn't match.");

            if (HavePathVariable())
                throw InvalidOperation("not using a time value for computation of jacobian, but a path variable is defined.");

            SetAndReset(variable_values);

            JacobianInPlace(J);
        }






        /**
        Evaluate the Jacobian matrix of the system, provided the system has no path variable defined.

        \throws std::runtime_error, if a path variable IS defined, but you didn't pass it a value.  Also throws if the number of variables doesn't match.
        \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

        \param variable_values The values of the variables, for the evaluation.
        */
        template<typename T>
        Mat<T> Jacobian(const Vec<T> & variable_values) const
        {
            if (variable_values.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("trying to evaluate jacobian, but number of variables doesn't match.");

            if (HavePathVariable())
                throw InvalidOperation("not using a time value for computation of jacobian, but a path variable is defined.");

            Mat<T> J(NumTotalFunctions(), NumVariables());
            JacobianInPlace(J,variable_values);
            return J;
        }




        /**
         Evaluate the Jacobian of the system, provided a path variable is defined for the system, in place.

         \throws std::runtime_error, if a path variable is NOT defined, and you passed it a value.  Also throws if the number of variables doesn't match.

         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

         \param J The matrix to write the Jacobian into.
         \param variable_values The values of the variables, for the evaluation.
         \param path_variable_value The current value of the path variable.
         */
        template<typename Derived, typename T>
        void JacobianInPlace(Mat<T> & J, const Eigen::MatrixBase<Derived> & variable_values, const T & path_variable_value) const
        {
            static_assert(std::is_same<typename Derived::Scalar, T>::value, "scalar types must be the same");

            if (variable_values.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("trying to evaluate jacobian, but number of variables doesn't match.");

            if (!HavePathVariable())
                throw InvalidOperation("trying to use a time value for computation of jacobian, but no path variable defined.");

            SetVariables(variable_values.eval());
            SetPathVariable(path_variable_value);
            JacobianInPlace(J);
        }





        /**
         Evaluate the Jacobian of the system, provided a path variable is defined for the system.

         \throws std::runtime_error, if a path variable is NOT defined, and you passed it a value.  Also throws if the number of variables doesn't match.
         \return The Jacobian matrix.

         \param variable_values The values of the variables, for the evaluation.
         \param path_variable_value The current value of the path variable.

         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
         */
        template<typename Derived, typename T>
        Mat<T> Jacobian(const Eigen::MatrixBase<Derived> & variable_values, const T & path_variable_value) const
        {
            static_assert(std::is_same<typename Derived::Scalar, T>::value, "scalar types must be the same");

            if (variable_values.size()!=NumVariables())
                throw InvalidArgument("trying to evaluate jacobian, but number of variables doesn't match.");

            if (!HavePathVariable())
                throw InvalidOperation("trying to use a time value for computation of jacobian, but no path variable defined.");

            Mat<T> J(NumTotalFunctions(), NumVariables());
            JacobianInPlace(J,variable_values, path_variable_value);
            return J;
        }


        /**
        \brief Compute the Jacobian of the system at the given variable and path-variable values.

        \tparam T The number type for evaluation (e.g. complex_dbl or complex_mp).
        \param variable_values The values of the variables.
        \param path_variable_value The current value of the path variable.
        \return The Jacobian matrix.
        */
        template<typename T>
        Mat<T> Jacobian(const Vec<T> & variable_values, const T & path_variable_value) const
        {
            if (variable_values.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("trying to evaluate jacobian, but number of variables doesn't match.");

            if (!HavePathVariable())
                throw InvalidOperation("using a time value for computation of jacobian, but no path variable is defined.");

            Mat<T> J(NumTotalFunctions(), NumVariables());
            JacobianInPlace(J,variable_values,path_variable_value);
            return J;
        }


        /**
        \brief Compute the time-derivative of a system.

        If \f$S\f$ is the system, and \f$t\f$ is the path variable this computes \f$\frac{dS}{dt}\f$.

        \tparam T The number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
        \throws std::runtime error if the system does not have a path variable defined.
        */
        template<typename Derived, typename T>
        void TimeDerivativeInPlace(Vec<T> & ds_dt,
                            const Eigen::MatrixBase<Derived> & variable_values,
                            const T & path_variable_value) const
        {
            static_assert(std::is_same<typename Derived::Scalar, T>::value, "scalar types must be the same");

            SetVariables(variable_values.eval());
            SetPathVariable(path_variable_value);
            TimeDerivativeInPlace(ds_dt);
        }






        /**
        \brief Compute the time-derivative of a system.

        If \f$S\f$ is the system, and \f$t\f$ is the path variable this computes \f$\frac{dS}{dt}\f$.

        \tparam T The number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
        \throws std::runtime error if the system does not have a path variable defined.
        */
        template<typename Derived, typename T>
        Vec<T> TimeDerivative(const Eigen::MatrixBase<Derived> & variable_values, const T & path_variable_value) const
        {
            static_assert(std::is_same<typename Derived::Scalar, T>::value, "scalar types must be the same");

            Vec<T> ds_dt(NumTotalFunctions());
            TimeDerivativeInPlace(ds_dt, variable_values, path_variable_value);
            return ds_dt;
        }








        /**
        \brief Compute the time-derivative of the system in place, after setting the variable values.

        \tparam T The number type for evaluation (e.g. complex_dbl or complex_mp).
        \param[out] ds_dt The vector into which to write dS/dt.
        \param variable_values The values of the variables.
        */
        template<typename Derived, typename T>
        void TimeDerivativeInPlace(Vec<T> & ds_dt,
                            const Eigen::MatrixBase<Derived> & variable_values) const
        {
            static_assert(std::is_same<typename Derived::Scalar, T>::value, "scalar types must be the same");

            SetVariables(variable_values.eval());
            TimeDerivativeInPlace(ds_dt);
        }






        /**
        \brief Compute the time-derivative of a system.

        If \f$S\f$ is the system, and \f$t\f$ is the path variable this computes \f$\frac{dS}{dt}\f$.

        \tparam T The number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
        \throws std::runtime error if the system does not have a path variable defined.
        */
        template<typename Derived, typename T>
        Vec<T> TimeDerivative(const Eigen::MatrixBase<Derived> & variable_values) const
        {
            static_assert(std::is_same<typename Derived::Scalar, T>::value, "scalar types must be the same");

            Vec<T> ds_dt(NumTotalFunctions());
            TimeDerivativeInPlace(ds_dt, variable_values);
            return ds_dt;
        }


        /**
        \brief Compute the time-derivative of the system in place, using the currently set variable values.

        \tparam T The number type for evaluation (e.g. complex_dbl or complex_mp).
        \param[out] ds_dt The vector into which to write dS/dt.
        \throws std::runtime_error if no path variable is defined.
        */
        template<typename T>
        void TimeDerivativeInPlace(Vec<T> & ds_dt) const
        {

            if(ds_dt.size() < static_cast<Eigen::Index>(NumNaturalFunctions()))
            {
                std::stringstream ss;
                ss << "trying to evaluate system in place, but number of input functions (" << ds_dt.size() << ") doesn't match number of system functions (" << NumNaturalFunctions() << ").";
                throw InvalidArgument(ss.str());
            }

            if (!HavePathVariable())
                throw InvalidOperation("computing time derivative of system with no path variable defined");

            if (!is_differentiated_)
                Differentiate();

            RequireStagedPoint<T>();
            AtStagedPrecision<T>([&]{
                TimeDerivBlocksInPlace<T>(ds_dt);
                // the patch doesn't move with time.  derivatives 0.
                if (IsPatched())
                    for (size_t ii = 0; ii < NumTotalVariableGroups(); ++ii)
                        ds_dt(static_cast<Eigen::Index>(ii + NumNaturalFunctions())) = T(0);
                CoerceBlockOutputPrecision(ds_dt);
            });
        }






        /**
        \brief Compute the time-derivative of a system.

        If \f$S\f$ is the system, and \f$t\f$ is the path variable this computes \f$\frac{dS}{dt}\f$.

        \tparam T The number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
        \throws std::runtime error if the system does not have a path variable defined.
        */
        template<typename T>
        Vec<T> TimeDerivative() const
        {
            if (!HavePathVariable())
                throw InvalidOperation("computing time derivative of system with no path variable defined");

            Vec<T> ds_dt(NumTotalFunctions());
            TimeDerivativeInPlace(ds_dt);
            return ds_dt;
        }

        /**
        Homogenize the system, adding new homogenizing variables for each VariableGroup defined for the system.

        \throws std::runtime_error, if the system is not polynomial, has a mismatch on the number of homogenizing variables and the number of variable groups (this would result from a partially homogenized system), or the homogenizing variable names somehow get screwed up by having duplicates.
        */
        void Homogenize();

        /**
        Homogenize the system reusing externally-supplied homogenizing variables -- one per affine
        variable group, in group order -- instead of minting fresh ones.  Used by
        `RandomizationBlock` so a wrapped operand system shares the owning system's homogenizing
        variables (the h-power deficit factors and the operand's functions must live in the same
        homogeneous coordinates).  Otherwise behaves exactly like `Homogenize()` on a fresh system.

        \throws std::runtime_error if the system is non-polynomial, already homogenized, or the
        number of supplied homogenizing variables does not equal the number of affine variable groups.
        */
        void Homogenize(VariableGroup const& provided_hom_vars);

        /**
        Checks whether a system is homogeneous, overall.  This means with respect to each variable group (including homogenizing variable if defined), homogeneous variable group, and ungrouped variables, if defined.

        \throws std::runtime_error, if the number of homogenizing variables does not match the number of variable_groups.
        \return true if homogeneous, false if not
        */
        bool IsHomogeneous() const;

        /**
        Checks whether a system is polynomial, overall.  This means with respect to each variable group (including homogenizing variable if defined), homogeneous variable group, and ungrouped variables, if defined.

        \throws std::runtime_error, if the number of homogenizing variables does not match the number of variable_groups.
        \return true if polynomial, false if not.
        */
        bool IsPolynomial() const;

        /**
        \brief Whether a function of the system applies an operation with a branch cut (a logarithm, a square root, a power whose exponent is not a fixed integer, an inverse trigonometric function) to something that depends on the variables.

        When this is false, the system's functions are analytic wherever their interval enclosures are finite: a polynomial or rational system, or one using the exponential, sine, cosine and tangent.  When it is true, an enclosure over a box that crosses a cut is finite and the function is not continuous there, so an interval certificate (the Krawczyk test) refuses the system.  Compiles the system's programs if they are not compiled yet.

        \return true if some block has such an operation.
        */
        bool HasBranchCutOperation() const;

        /**
        \brief Whether the system's functions or their derivatives use an operation outside the field operations: a power whose exponent is not a fixed integer, an exponential, a logarithm, a square root or a trigonometric function, an operation on constants included.

        The double interval types (`complex_iv_dbl`) have sums, differences, products, quotients and integer powers and nothing else, so they evaluate exactly the systems for which this is false; a system for which it is true is evaluated over the multiprecision intervals.  Compiles the system's programs if they are not compiled yet.

        \return true if some block has such an operation.
        */
        bool HasTranscendentalOperation() const;

        /**
        \brief Whether the system's evaluation over intervals, the one whose enclosures it holds, found the operand box of an operation with a branch cut meeting that cut.

        Over a box that meets the cut of a logarithm, a square root, a power with an exponent that is not a fixed integer, or an inverse trigonometric function, the enclosures are finite and correct, and the function is not analytic on the box.  When this is false, the functions and derivatives the system computed are analytic on the box wherever their enclosures are finite, which is what an interval certificate of a root needs (the Krawczyk test asks, after evaluating the Jacobian over its box).

        \return true if some block's evaluation met a cut.
        \throws InvalidOperation if the system holds no evaluation over intervals at the boxes and the precision now set (it was never evaluated over intervals, or the precision changed since): there is then nothing to report, and "no" would be a wrong answer to a question asked for safety.  An evaluation at a point, in double or at the same precision in multiple precision, leaves the interval enclosures and this report as they were.
        */
        bool IntervalEvaluationMetBranchCut() const;


        //////////////////
        //
        //  Nummers --   functions which get the numbers of things.
        //
        //////////////////


        /**
         Get the number of functions in this system, excluding patches.
         */
        size_t NumNaturalFunctions() const;

        /**
        Get the number of patches in this system.
        */
        size_t NumPatches() const
        {
            return patch_.NumVariableGroups();
        }

        /**
        Get the total number of functions, including patches
        */
        size_t NumTotalFunctions() const;

        /**
         Get the total number of variables in this system, including homogenizing variables.
         */
        size_t NumVariables() const;

        /**
         Get the number of variables in this system, NOT including homogenizing variables.
        */
        size_t NumNaturalVariables() const;

        /**
         Get the number of *homogenizing* variables in this system
         */
        size_t NumHomVariables() const;

        /**
         Get the homogenizing variables, one per affine variable group (in group order), or
         an empty container if the system is not homogenized.
         */
        VariableGroup const& HomogenizingVariables() const { return homogenizing_variables_; }

        /**
         Get the ungrouped variables: those declared to the system but placed in no affine and
         no projective group.
         */
        VariableGroup const& UngroupedVariables() const { return ungrouped_variables_; }

        /**
        Get the total number of variable groups in the system, including both affine and homogenous.  Ignores the ungrouped variables, because they are not in any group.
        */
        size_t NumTotalVariableGroups() const;

        /**
         Get the number of affine variable groups in the system
        */
         size_t NumVariableGroups() const;


        /**
         get the number of variables which are ungrouped.
         */
         size_t NumUngroupedVariables() const;

        /**
         Get the number of homogeneous variable groups in the system
        */
         size_t NumHomVariableGroups() const;


        /**
         Get the number of constants in this system
         */
        size_t NumConstants() const;

        /**
         \brief Get the number of parameters in this system: the variables that have the parameter role.
         \return The number of parameters.
         */
        size_t NumParameters() const;

        /**
         \brief Get the parameters of this system, in the order they were added.
         \return The variables that have the parameter role.
         */
        VariableGroup const& Parameters() const;

        /**
         \brief Whether every parameter of this system has a value, its slices included.  A system
         without parameters or slices answers yes.  A system for which this is false is a family
         that is not yet a member, and cannot be evaluated.
         \return Whether the system can be evaluated, as far as its parameters go.
         */
        bool HasEveryParameterValue() const;

        /**
         \brief Whether a parameter of this system has a value.
         \param parameter The parameter.
         \return Whether it has one.
         \throws InvalidArgument if the variable is not a parameter of this system.
         */
        bool HasParameterValue(Var const& parameter) const;

        /**
         \brief Get the value of a parameter of this system, held exactly as it was given.
         \param parameter The parameter.
         \return Its value.
         \throws InvalidArgument if the variable is not a parameter of this system.
         \throws InvalidOperation if the parameter has no value.
         */
        ExactNumber const& ParameterValue(Var const& parameter) const;





        ///////////////////
        //
        // Setters -- templated.
        //
        ///////////////

        /**
         Set the values of the variables to be equal to the input values

         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.
         \throws std::runtime_error if the number of variables doesn't match.

         The ordering of the variables matters.

         * The AffHomUng ordering is 1) variable groups, with homogenizing variable first. 2) homogeneous variable groups. 3) ungrouped variables.
         * The FIFO ordering uses the order in which the variable groups were added.

         The path variable is not considered a variable for this operation.  It is set separately.

         \param new_values The new updated values for the variables.

         \see SetPathVariable
         \see Variables
         */
        template<typename T>
        void SetVariables(const Vec<T> & new_values) const
        {
            if (new_values.size()!= static_cast<Eigen::Index>(NumVariables()))
            {
                throw InvalidArgument("variable vector of different length from system-owned variables in SetVariables");
            }

            // ALIGN to the incoming point rather than refusing it (#377).  A System's
            // precision is not an invariant the caller must maintain by hand: the caller's
            // intent is always just "evaluate f at x", and x carries the precision that
            // evaluation should happen at.  Aligning here pushes the new precision down to
            // every block (each block re-tags its SLP's memory and rebuilds its constants
            // from their exact recipes), to the stored path value, and to the patch, so the
            // whole System is consistent for the evaluation that follows.
            //
            // Refusing was not merely unergonomic, it was inescapable in one direction: a
            // block's SLP takes its memory precision from the ambient DefaultPrecision() at
            // lazy compile time while the System keeps whatever it was told, and once those
            // diverge, System::precision(n) cannot repair it -- both it and
            // StraightLineProgram::Precision(n) short-circuit when handed the value they
            // already hold.  See the SLP-side note in SetVariableValues.
            //
            // Deliberately NOT behind BERTINI_DISABLE_PRECISION_CHECKS: this is required
            // behaviour, not a debug assertion.  A system with no variables (a constant) has
            // an empty point and so carries no precision to read.
            // NO fan-out.  Every evaluable type self-aligns from the point it is handed --
            // each block, the patch and the SLP all do it under SyncPrecision -- so there is
            // nothing to push down from here and nothing to keep in sync (ADR-0057).

            // Blocks are value-in: the polynomial block feeds this stored vector into its SLP, the
            // structured blocks compute on it directly, and the patch reads it too (see
            // EvalBlocksInPlace).  The shared Variable nodes are no longer written during evaluation
            // (ADR-0027), so the node DAG stays read-only across threads.
            std::get<Vec<T> >(current_variable_values_) = new_values;
        }



        /**
         Set the current value of the path variable.

         \throws std::runtime_error, if a path variable is not defined.
         \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

         \param new_value The new updated values for the path variable.
         */
        template<typename T>
        void SetPathVariable(T const& new_value) const
        {
            if (!have_path_variable_)
                throw InvalidOperation("trying to set the value of the path variable, but one is not defined for this system");

            // Store the path value in the System's own per-thread buffer, NOT the shared node.
            // Blocks are value-in and receive the path value as an argument (see EvalBlocksInPlace /
            // CurrentPathValue), so the path-variable node is never read during evaluation (ADR-0027).
            std::get<T>(current_path_value_) = new_value;
        }


        /**
        \brief Stage the system's current point (variables and path value) for a subsequent Eval/Jacobian.

        Formerly also reset the function-tree node caches; node-level evaluation is gone, so there is
        nothing to reset -- the SLP carries its own state.

        \tparam T The number type.
        \param new_space The new variable values.
        \param new_time The new path-variable value.
        */
        template<typename T>
        void SetAndReset(Vec<T> const& new_space, T const& new_time) const
        {
            SetVariables(new_space);
            SetPathVariable(new_time);
        }

        /**
        \brief Stage the system's current point (variables only) for a subsequent Eval/Jacobian.

        \tparam T The number type.
        \param new_space The new variable values.
        */
        template<typename T>
        void SetAndReset(Vec<T> const& new_space) const
        {
            SetVariables(new_space);
        }









        //////////////////
        //
        //  Adders  --   functions which add things to the system.
        //
        //////////////////


        /**
         Add a variable group to the system.  The system may be homogenized with respect to this variable group, though this is not done at the time of this call.

         \param v The variable group to add.
         */
        void AddVariableGroup(VariableGroup const& v);


        /**
         \brief Replace the entire variable-group structure of the system.

         Clears all existing affine, homogeneous, and ungrouped variables (and any
         homogenizing variables introduced by a prior Homogenize), then installs the
         supplied groups as the system's affine variable groups, in order.  The path
         variable, if any, is preserved.

         \param groups The affine variable groups to install.
         */
        void SetVariableGroups(std::vector<VariableGroup> const& groups);


        /**
         Add a homogeneous (projective) variable group to the system.  The system must be homogeneous with respect to this group, though this is not verified at the time of this call.

         \param v The variable group to add.
         */
        void AddHomVariableGroup(VariableGroup const& v);



        /**
         Add variables to the system which are in neither a regular variable group, nor in a homogeneous group.  This is likely used for user-defined systems, Classic userhomotopy: 1;.

         \param v The variable to add.
         */
        void AddUngroupedVariable(Var const& v);


        /**
         Add variables to the system which are in neither a regular variable group, nor in a homogeneous group.  This is likely used for user-defined systems, Classic userhomotopy: 1;.

         \param v The variables to add.
         */
        void AddUngroupedVariables(VariableGroup const& v);


        /**
         \brief Give a variable the parameter role in this system.

         A parameter is a variable the functions may mention that is not solved for: it is an
         input of the system, given a value by Specialize or SetParameterValues, and it counts as
         a coefficient for degrees.  A system with parameters is a family of systems, one for each
         choice of their values.

         A variable has one role in a system: one that is in a variable group, is ungrouped, is a
         homogenizing variable or is the path variable cannot also be a parameter.

         \param parameter The variable to make a parameter.
         \throws InvalidArgument if the variable is null, or already has a role in this system.
         */
        void AddParameter(Var const& parameter);


        /**
         \brief Give several variables the parameter role in this system.  \see AddParameter
         \param parameters The variables to make parameters, in order.
         \throws InvalidArgument if one of them is null, or already has a role in this system; none is added then.
         */
        void AddParameters(VariableGroup const& parameters);


        /**
         \brief A copy of this system with the given parameters given the given values.

         The parameters stay parameters.  The copy shares this system's compiled program, and has
         its own values.  Parameters the values do not name keep what they have here, so
         specializing may be partial, and may be repeated.

         \param values The values to give.
         \return The specialized system.
         \throws InvalidArgument if a value is for a variable that is not a parameter of this system.
         */
        System Specialize(ParameterValues const& values) const;


        /**
         \brief Give parameters of this system values, in place.  \see Specialize

         This is what a solver does to its own copy of a homotopy before a path.

         \param values The values to give.  Parameters they do not name keep what they have.
         \throws InvalidArgument if a value is for a variable that is not a parameter of this system.
         */
        void SetParameterValues(ParameterValues const& values);


        /**
         \brief Give every parameter of this system a value, in place, in the order of Parameters().

         \param values One value per parameter, each kept as the binary number it is, at its own precision.
         \throws InvalidArgument if the number of values is not the number of parameters.
         */
        void SetParameterValues(Vec<complex_mp> const& values);


        /**
         \brief Take another system's parameters, and their values, into this one.

         What an operation that merges another system's functions into this system's does first
         (Concatenate, +=): the functions bring the parameters they mention.  A parameter both
         systems have is kept once.

         \param other The system whose parameters to take.
         \param operation The name of the operation, for an error message.
         \throws InvalidArgument if a parameter of the other system has another role in this one,
                 or if the two systems give one parameter two different values.
         */
        void AdoptParametersFrom(System const& other, std::string const& operation);



        /**
         Add a function to the system, as a bare expression.

         \param F The function to add.
         */
        void AddFunction(Nd const& F);


        /**
         Add some functions to the system.

         \param F The functions to add.
         */
        void AddFunctions(std::vector<Nd> const& F);

        /**
        \brief Append an evaluation block (products-of-linears, blend, ...).

        A block-composed system evaluates its blocks (in the order added) instead of the
        function-tree / SLP functions; blocks contribute the leading "natural" rows, with
        any patch appended after, exactly as for a classic system.

        The block keeps the name it has, if it has one.

        \param b The block.
        \throws InvalidArgument if the block has a name that another block of this system, or
                one of its variables, already has.
        */
        void AddBlock(Block b);

        /**
        \brief Append an evaluation block and give it a name.

        \param b The block.
        \param name Its name in this system; empty for none.
        \throws InvalidArgument if another block of this system, or one of its variables, has
                that name already, or if the block is the polynomial block, which has no name.
        */
        void AddBlock(Block b, std::string const& name);

        /**
        \brief Add a slice to this system, with no name.

        Every slice of a system is a parameter of it: the slice given here is its first value,
        and Specialize or SetParameterValues give it another.  It is reached by its place:
        `Slices()`.  Linear rows that are equations of the problem, with coefficients that stay,
        are added as a linear-forms block (`AddBlock`) and are not slices.

        If this system has been homogenized, the slice's constant terms are folded onto the
        homogenizing variable, as the system's own functions were.

        \param slice The slice, over this system's variables.
        \throws InvalidArgument if the slice is over another number of variables.
        \throws NotSupported for a homogenized system with more than one affine variable group.
        */
        void AddSlice(Slice const& slice);

        /**
        \brief Add a slice to this system, and name it.  \see AddSlice(Slice const&)

        \param slice The slice, over this system's variables.
        \param name Its name in this system; empty for none.
        \throws InvalidArgument if the slice is over another number of variables, or the name is
                already the name of a block or a variable of this system.
        \throws NotSupported for a homogenized system with more than one affine variable group.
        */
        void AddSlice(Slice const& slice, std::string const& name);

        /**
        \brief Add a slice that has no value yet, with no name: a number of linear forms over this
        system's variables, to be given coefficients by Specialize or SetParameterValues.

        Until it has them the system cannot be evaluated, as with a parameter symbol that has no
        value.

        \param dimension The number of linear forms; at least one.
        \throws InvalidArgument if the dimension is zero.
        \throws NotSupported for a homogenized system with more than one affine variable group.
        */
        void AddSliceOfDimension(unsigned dimension);

        /**
        \brief Add a slice that has no value yet, and name it.  \see AddSliceOfDimension(unsigned)

        \param dimension The number of linear forms; at least one.
        \param name Its name in this system; empty for none.
        \throws InvalidArgument if the dimension is zero, or the name is already the name of a
                block or a variable of this system.
        \throws NotSupported for a homogenized system with more than one affine variable group.
        */
        void AddSliceOfDimension(unsigned dimension, std::string const& name);

        /// \brief How many slices this system has.
        /// \return The count.
        size_t NumSlices() const;

        /// \brief This system's slices, in the order they were added.
        /// \return A handle to each.
        std::vector<SliceValuedParameter> Slices() const;

        /// \brief The slice with a name.
        /// \param name The name.
        /// \return Its handle.
        /// \throws InvalidArgument if no slice of this system has that name.
        SliceValuedParameter SliceNamed(std::string const& name) const;

        /// \brief Whether a slice of this system has a value.  One added with `AddSliceOfDimension`
        /// has none until it is given one.
        /// \param slice The handle.
        /// \return Whether it has coefficients.
        /// \throws InvalidArgument if it is not a slice of this system.
        bool HasSliceValue(SliceValuedParameter const& slice) const;

        /// \brief The value a slice of this system has now, over this system's variables as the
        /// user wrote them.
        /// \param slice The handle.
        /// \return The slice.
        /// \throws InvalidArgument if it is not a slice of this system.
        /// \throws InvalidOperation if it has no value yet.
        Slice SliceValue(SliceValuedParameter const& slice) const;

        /// \brief Whether one of this system's blocks has a name.
        /// \param name The name.
        /// \return Whether a block has it.
        bool HasBlockNamed(std::string const& name) const;

        /// Read-only access to the system's evaluation blocks (in evaluation order).  For
        /// introspection / testing -- e.g. reading a RandomizationBlock's matrix; the variant
        /// itself stays out of the Python surface.
        std::vector<Block> const& Blocks() const { return blocks_; }

        /// \brief Every linear-forms block of this system as a Slice, one per block, whether the
        /// block is a slice of the system or linear forms added as equations (empty if the system
        /// has none).  The way to read such a block's coefficients without the Block variant; for
        /// the system's slices alone, by handle, see `Slices()` and `SliceValue()`.
        /// Defined in system.cpp (needs the full Slice type).
        /// \return The slices, over this system's variables, in block order.
        /// \throws InvalidOperation if one of them is a slice with no value yet.
        std::vector<Slice> LinearFormsAsSlices() const;

        /// Remove the polynomial block (the System's natural functions), leaving any structured
        /// blocks and the variable structure / patch intact.  Used to turn a copy of a System
        /// into a homotopy shell whose rows come from a blend block rather than its own
        /// functions (FormHomotopy): `h = target; h.ClearFunctions(); h.AddBlock(blend);`.
        void ClearFunctions()
        {
            ThrowIfSealed("ClearFunctions");
            for (auto it = blocks_.begin(); it != blocks_.end(); )
            {
                if (std::holds_alternative<blocks::PolynomialBlock>(*it))
                    it = blocks_.erase(it);
                else
                    ++it;
            }
            InvalidateDifferentiation();
        }

        /// \brief Whether this system is evaluated from blocks rather than the function tree.
        bool HasBlocks() const { return !blocks_.empty(); }

        /// Does the system have any non-polynomial (structured) block -- products-of-linears,
        /// linear-forms, blend?  Every system has a PolynomialBlock for its functions after the
        /// fold, so HasBlocks() is no longer the right test for "needs whole-System blending";
        /// this is.  (e.g. an MHom start system has a products block; a total-degree start does not.)
        bool HasStructuredBlocks() const
        {
            for (auto const& b : blocks_)
                if (!std::holds_alternative<blocks::PolynomialBlock>(b))
                    return true;
            return false;
        }

        /// \brief Remove all evaluation blocks (the system reverts to its function-tree
        /// functions).  Mainly for testing the block path against the function-tree path.
        void ClearBlocks() { ThrowIfSealed("ClearBlocks"); blocks_.clear(); }


        ////////////////////
        //
        //  content identity (ADR-0042)
        //
        //////////////////

        /**
        \brief The canonical exact text encoding of this system -- the persistent-identity
        substrate (ADR-0042).

        Versioned (`b2sysenc/1` header, which also pins the session canonicalization settings),
        exact (coefficients by their exact digits), and deterministic: everything
        evaluation-relevant is included (functions, variable groups + types + time order, path
        variable, parameters, patch and randomization/blend coefficients -- randomness is
        identity), and only transient eval state is excluded.  Any change to what this emits is
        digest-breaking: bump the version and the golden fixture in the same commit.
        */
        std::string CanonicalEncodingText() const;

        /**
        \brief Rebuild a system from its canonical encoding text -- the inverse of
        CanonicalEncodingText(), and the way an archived system comes back to life.

        The records archive stores every system and homotopy as this exact text (the digest
        preimage), so this is what makes a record reloadable: the rebuilt system's
        ContentDigest() equals the archived digest, which is the proof it is the same object.
        Every node is rebuilt through the intern tables, every block with its exact
        coefficients (at their stored precisions), the patch with its coefficients, and operand
        systems inside randomization and blend blocks recursively.

        Refuses loudly (std::runtime_error) an encoding whose version is not the one this build
        writes, one written under different session canonicalization settings (monomial order,
        canonicalize-by-default, power-fold: they are in the header because they shape the
        trees, so decoding under other settings would not reproduce the digest), and any text
        that does not fit the grammar.

        \param text The canonical encoding, as CanonicalEncodingText() produced it.
        \return The rebuilt system, unsealed and mutable like a freshly parsed one.
        */
        static System FromCanonicalEncoding(std::string const& text);

        /**
        \brief The persistent content digest: SHA-256 of CanonicalEncodingText().

        Stable across runs, compilers, and sessions -- the L2 identity key a solutions
        database references systems (and homotopies) by.
        */
        detail::Digest256 ContentDigest() const;

        /**
        \brief The digest of this system with its parameters' values left out: the identity of
        the parameterized system (the family), whichever member this is.

        Two members of one family have the same ParameterizedSystemDigest() and different
        ContentDigest().  For a system without parameters the two are equal.

        \return SHA-256 of the canonical encoding with no parameter values in it.
        */
        detail::Digest256 ParameterizedSystemDigest() const;

        /**
        \brief The canonical encoding with every parameter value left out: the text
        ParameterizedSystemDigest() is the SHA-256 of.

        Every parameter symbol's value is `-`, a slice is its shape (`shape R C`), and a moving
        slice of a homotopy is its shape with no ends and no gamma's value.  Everything else is as
        in CanonicalEncodingText(), the patch included.

        \return The text.
        */
        std::string ParameterizedSystemEncodingText() const;

        /**
        \brief Rebuild a system from the text ParameterizedSystemEncodingText() writes: the family,
        with no parameter values.

        Each parameter symbol comes back with no value, as one added with AddParameter has
        none; each slice comes back as one added with AddSliceOfDimension, with its shape and no
        value; and each moving slice with its shape, no ends and no gamma's value.  The rebuilt
        system's ParameterizedSystemDigest() equals the one the text was written from.
        FromCanonicalEncoding refuses this text when it has a slice, and this function refuses a
        text with any value in it.

        \param text The text, as ParameterizedSystemEncodingText() produced it.
        \return The rebuilt system, unsealed and mutable like a freshly parsed one.
        \throws ParseError, InvalidOperation as FromCanonicalEncoding does, and ParseError for a
                value in the text.
        */
        static System FromParameterizedSystemEncoding(std::string const& text);

        /**
        \brief Whether this system and another are members of one family: the same parameterized
        system, whatever values their parameters have, or have not, been given.

        A family and each of its members are in the same family.  Two systems without parameters
        are in the same family exactly when they are the same system.  The answer comes from what
        the systems are, not from how they were made: neither holds a reference to the other.

        \param other The other system.
        \return Whether the two have equal ParameterizedSystemDigest().
        */
        bool IsSameFamily(System const& other) const;

        /**
        \brief In-process hash derived from ContentDigest() (its first 8 bytes).

        IsSame(other) implies equal Hash() by construction.
        */
        std::size_t Hash() const;

        /**
        \brief Content equality: equal ContentDigest().

        \param other The system to compare against.
        \return true iff the two systems have identical canonical encodings.
        */
        bool IsSame(System const& other) const;

        /**
        \brief Seal this system: memoize its ContentDigest() and forbid structural mutation
        (hashcons-on-freeze, ADR-0042).  Idempotent.

        After sealing, structural mutators (AddFunction, Homogenize, AutoPatch, ...) throw
        std::logic_error; transient operations (SetVariables, precision, Differentiate,
        evaluation) remain allowed.  Copying a sealed system yields an UNSEALED copy -- the
        copy-on-write escape hatch.  ("Seal", not "freeze": ADR-0027's freeze set is
        evaluation-time input currying, a different concept; they compose.)
        */
        void Seal();

        /// \brief Whether this system has been sealed against structural mutation (ADR-0042).
        bool IsSealed() const;

        /**
        \brief Re-intern every node this system holds after deserialization (ADR-0042).

        Deserialization constructs nodes outside the intern tables, so a loaded system's
        nodes would fork the intern universe.  This remaps functions, constant
        subfunctions, variable groups, homogenizing variables, path variable, parameters,
        the pre-homogenization snapshot, and every node-holding block (operand systems
        recursively) through node::Reintern with ONE shared memo -- so group members and
        in-tree variables remain the same objects.  Derived caches referencing old nodes
        (derivatives, SLPs, the ordering cache) are dropped and recompute on demand.

        Content is unchanged (the digest is invariant), so this is allowed on a sealed
        system.  Loading a System from an archive calls this itself (ADR-0068), so a caller
        rarely needs to; LoadSystemUnified goes one step further and interns the System.

        \param memo The pass's memo; share it when re-interning several loaded objects.
        */
        void ReinternNodes(node::ReinternMemo& memo);

        /// \brief Build an equivalent **pure function-tree** System: every block's functions
        /// expressed as function-tree nodes, gathered into a single PolynomialBlock, with the
        /// same variables, path variable, and patch (the patch is reused, not re-expressed).
        ///
        /// This is a verification / interop oracle — the block path exists for performance and
        /// precision control, so this is NOT a replacement for block evaluation.  It lets the
        /// block-composed evaluation be cross-checked against the function-tree path
        /// (eval / Jacobian must agree).  Scoped to the current block types; a block that cannot
        /// be expanded throws.
        System ExpandToFunctionTree() const;

        /// \brief The system's natural (pre-patch) functions as function-tree expression nodes,
        /// expanding any structured block.  Used by ExpandToFunctionTree and, recursively, by
        /// BlendBlock expansion (a blend is sum_i c_i(t) * operand_i, each operand expanded).
        std::vector<Nd> NaturalFunctionsAsNodes() const;

        /**
         \brief The system's functions in user coordinates: as the user wrote them, in the variables
         the user declared, without the homogenizing variables or the patch (ADR-0013, ADR-0096).

         For a system never homogenized these are NaturalFunctionsAsNodes().  For a homogenized one
         they are the functions as they stood just before the first homogenization.

         \throws InvalidOperation if functions were added after the system was homogenized: whether
         such a function was written in the user's coordinates or the internal ones cannot be told,
         so the system has no known form in user coordinates.
        */
        std::vector<Nd> NaturalFunctionsInUserCoordinates() const;

        /**
         \brief The kind of each variable group, in the order the groups were declared: one entry per
         affine group, per projective group, and per ungrouped variable.  The variable ordering
         follows it (FIFO).
        */
        std::vector<VariableGroupType> const& VariableGroupDeclarationOrder() const
        {
            return time_order_of_variable_groups_;
        }


        /**
        \brief Randomize an overdetermined system down to a square one, returning a NEW system.

        An overdetermined system (N natural functions, n variables, N > n) is replaced by n generic
        combinations whose isolated solutions still contain this system's -- the standard squaring-up
        so the isolated solutions can be found by homotopy continuation (solve the square result,
        then discard the extraneous solutions by re-evaluating this system).

        The returned system carries a single `RandomizationBlock` wrapping a copy of this system; the
        combination is `g_i = sum_j R_ij f_j` (the block applies the homogenizing-variable powers
        needed when the functions differ in degree).  **This system is not mutated** -- any internal
        degree sorting happens on the copy.

        Auto form: for a single affine variable group the functions are sorted by descending degree
        and `R = [I | C]` (C random), giving the optimal total-degree path count (the product of the
        n largest degrees); for several variable groups a dense random `R` is used with a common
        target multidegree.

        \throws std::runtime_error if the system is underdetermined (fewer functions than variables).
        */
        System Randomize() const;

        /**
        \brief Randomize down to a chosen number of functions, returning a NEW system.

        Like the auto Randomize(), but instead of squaring to the affine dimension this produces
        exactly `codimension` generic combinations of this system's natural functions -- the general
        "randomize down to codimension c" used when studying lower-dimensional components (e.g. in
        numerical irreducible decomposition), where `codimension` is the number of functions kept.
        `codimension == 1` yields a single function.  The functions are sorted by descending degree
        (on a copy -- this system is not mutated) so the `codimension` largest-degree functions land
        on the identity block, keeping the total-degree path count optimal.

        \param codimension The number of randomized functions to produce.  Must be positive and
        strictly less than the number of natural functions (randomization must reduce the count).
        \throws std::runtime_error if `codimension < 1`, or if `codimension` is greater than or equal
        to the number of natural functions (cannot randomize to the same or more functions).
        */
        System Randomize(int codimension) const;

        /**
        \brief Randomize using a caller-supplied (exact) coefficient matrix R, leaving the functions
        in their current order.  R has one row per desired randomized function and one column per
        natural function of this system.  Returns a NEW system; this one is not mutated.

        \throws std::runtime_error if R's column count does not equal this system's natural-function count.
        */
        System Randomize(Mat<complex_mp> const& R) const;

        /**
        \brief The randomization matrix R of a system produced by Randomize() (its first
        RandomizationBlock's n x N coefficient matrix).

        \throws std::runtime_error if this system carries no randomization block.
        */
        Mat<complex_mp> RandomizationMatrix() const;







        /**
         Add a constant function to the system.  Constants must not depend on anything which can vary -- they're constant!

         \param C The constant to add.
         */
        void AddConstant(NE const& C);




        /**
         Add a variable as the Path Variable to a System.  Will overwrite any previously declared path variable.

         \param v The new path variable.
         */
        void AddPathVariable(Var const& v);


        /**
        Query whether a path variable is set for this system

        \return true if have a path variable, false if not.
        */
        bool HavePathVariable() const;

        /// \brief Get the system's path variable (throws if none is defined).
        const Var& GetPathVariable() const;

        /**
        \brief The same homotopy with its path variable replaced by an expression in a new one.

        Returns a new System in which every occurrence of this system's path variable t is
        replaced by `path_variable_as`, an expression in `new_path_variable` w alone, and w is the
        path variable.  This system is not changed.  The result is H(x, t(w)), so it is tracked in
        w by any tracker, and its dH/dw is H_t * t'(w), by differentiation of the substituted
        expressions.  Every kind of block is substituted: the functions of a polynomial block, the
        coefficients of a blend (its operands are autonomous in t), the weights of a parameter
        homotopy's moving slice; linear-forms, products-of-linears and randomization blocks have no
        path variable of their own.  A block that depends on t holds that dependence as nodes so
        that it can be substituted (ADR-0129).

        The substitution changes only how time is measured, never the functions of the space
        variables: at a time w the result is the same polynomial in x as this system at t(w).  So
        a tracker's adaptive-precision bounds, which bound the error of evaluating that
        polynomial, are this system's.

        The Cauchy endgame builds its log-polar homotopy this way, t = c + e^w, on which its
        circles, radial moves and spirals are straight segments in w (ADR-0098).

        \param new_path_variable The new path variable w.  Its name must differ from every variable
        of the system and from the current path variable's.
        \param path_variable_as The current path variable as an expression in w; it may use no
        other variable.
        \return The substituted homotopy, unsealed.
        \throws InvalidOperation if this system has no path variable, or randomizes a homotopy
        (which cannot be evaluated: a randomization does not pass its operand the time).
        \throws InvalidArgument if the expression uses a variable other than w, or w's name is taken.
        */
        System SubstitutePathVariable(Var const& new_path_variable, Nd const& path_variable_as) const;

        /**
         \brief Collect the names of every variable the user could reference.

         Gathers names from all variable groups (ungrouped, affine, projective),
         the homogenizing variables, and the implicit parameters.  Reads the raw
         group members directly, so it is safe on a partially-built or
         not-yet-homogenized system (unlike VariableOrdering, which throws on a
         hom-var/affine-group mismatch).  The path variable itself is not included.

         Used to guarantee an auto-constructed homotopy's path variable never
         collides with a user variable.  \see UniquePathVariableName, AddPathVariable.

         \return The set of variable/parameter names in the system.
         */
        std::set<std::string> VariableNameSet() const;

        /**
         Order the variables, by the order in which the groups were added.

         This function returns the variables in First In First Out (FIFO) ordering.

         Homogenizing variables precede affine variable groups, so that groups always are grouped together.

        This function freshly constructs the ordering every time. If you want to use the cached value, \see Variables.

         \throws std::runtime_error, if there is a mismatch between the number of homogenizing variables and the number of variable_groups.  This would happen if a system is homogenized, and then more stuff is added to it.
        */
        VariableGroup VariableOrdering() const;

        /**
        \brief The variables of the user's coordinates, in the order the coordinates of a point in the
        user's coordinates come in: VariableOrdering without the homogenizing variables.

        A point DehomogenizePoint gives back, and every point a result hands out in the user's
        coordinates, has one coordinate for each of these, in this order.  It is the same whether or
        not the system has been homogenized.

        \return The variables, the groups in the order they were added.
        */
        VariableGroup UserVariableOrdering() const;


        /**
         Get the variables in the problem.

         Returns the variable ordering, constructing it if necessary.
        */
        const VariableGroup& Variables() const;

        /**
        \brief Get an affine variable group the class has defined.

        It is up to you to ensure this group exists.
        */
        VariableGroup const& AffineVariableGroup(size_t index) const
        {
            return variable_groups_[index];
        }
        /**
        \brief Get the sizes of the variable groups, according to the current ordering
        */
        std::vector<unsigned> VariableGroupSizes() const
        {
            return VariableGroupSizesFIFO();
        }

        /**
        \brief Dehomogenize a point, using the variable grouping / structure of the system.

        The result is at the precision that contains the point (its largest), whatever the thread's.

        \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

        \throws std::runtime_error, if there is a mismatch between the number of variables in the input point, and the total number of var
        */
        template<typename T>
        Vec<T> DehomogenizePoint(Vec<T> const& x) const
            {

                if (x.size()!=static_cast<Eigen::Index>(NumVariables())){
                    std::stringstream message;
                    message << "dehomogenizing point with incorrect number of coordinates. input has ";
                    message << x.size();
                    message << " but system expects ";
                    message << NumVariables();
                    throw InvalidArgument(message.str());
                }

                if (!have_ordering_)
                    ConstructOrdering();

                // The dehomogenized point is at the precision that contains the point, never the
                // thread's: each coordinate is made, and divided, at the thread's precision, so a
                // point that ended in double would otherwise come back at whatever precision the
                // thread had (#656).
                if constexpr (IsVariablePrecision<T>::value)
                    if (x.size() > 0)
                    {
                        const ScopedThreadPrecision at_the_point(MaxPrecision(x));
                        return DehomogenizePointFIFO(x);
                    }
                return DehomogenizePointFIFO(x);
            }


        /**
        \brief The infinity norm of a point after dehomogenization.

        This is the single canonical "how big is this point, in user coordinates" measurement.
        An endpoint going to infinity has its dehomogenized coordinates blow up, so this is what
        the endgames test against `Security::max_norm` to detect divergence, and what the
        zero-dim solver tests against `endpoint_finite_threshold` to classify finite/infinite
        endpoints.  Routing both through here keeps those decisions consistent: never compare the
        raw internal (homogenized, on-patch) coordinates, which carry the homogenizing variable
        and patch scaling.

        \tparam T the number-type of the point.  Returns the associated real magnitude type.
        */
        template<typename T>
        auto InfinityNormOfDehomogenized(Vec<T> const& x) const
        {
            auto const d = DehomogenizePoint(x);
            if (!HaveAuxiliaryCoordinates())
                return d.template lpNorm<Eigen::Infinity>();

            // the value type, not decltype(abs(...)): a multiprecision abs() is an expression
            // template, and a variable of that type cannot be reassigned in the loop
            using std::abs;
            using RealT = typename NumTraits<T>::Real;
            RealT biggest{0};
            for (Eigen::Index k{0}; k < d.size(); ++k)
                if (!CoordinateIsAuxiliary(static_cast<unsigned>(k)))
                {
                    RealT const a = abs(d(k));
                    if (a > biggest) biggest = a;
                }
            return biggest;
        }


        /**
        \brief How much an error in a point's internal coordinates can grow on the way to the user's.

        If every internal coordinate of `x` moves by at most `delta`, the dehomogenized point moves
        by at most `delta` times this, in the infinity norm, to first order in `delta`.  An affine
        group carried by a homogenizing coordinate `h` has user coordinates `y / h`, which move by
        at most `(1 + |y / h|) delta / |h|`; a group the system does not dehomogenize moves by
        `delta`.  The result is the largest over the groups.  It is below 1 where the internal
        coordinates are larger than the user's, as on a patch that is nearly degenerate at `x`, and
        a group's own value never stands in for another's.

        It converts an accuracy asked of the user's point into one for Newton's method, which
        works in the internal coordinates (b2#605).

        \tparam T The point's number type.
        \param x The point, in this system's internal (homogenized, on-patch) coordinates.
        \return The growth factor.  Infinite if a homogenizing coordinate is zero.
        */
        template<typename T>
        auto DehomogenizationErrorGrowth(Vec<T> const& x) const
        {
            using std::abs;
            using RealT = typename NumTraits<T>::Real;

            if (x.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("measuring the dehomogenization of a point with the wrong number of coordinates");

            if (!have_ordering_)
                ConstructOrdering();

            bool const is_homogenized = homogenizing_variables_.size()!=0;
            RealT growth{0};

            unsigned affine_group_counter = 0;
            unsigned hom_group_counter = 0;
            Eigen::Index hom_index = 0;   // index into x, as in DehomogenizePointFIFO

            for (auto& iter : time_order_of_variable_groups_)
            {
                switch (iter){
                    case VariableGroupType::Affine:
                    {
                        auto const group_size = variable_groups_[affine_group_counter++].size();
                        if (is_homogenized)
                        {
                            RealT const h = abs(x(hom_index++));
                            RealT biggest{0};
                            for (unsigned ii = 0; ii < group_size; ++ii)
                            {
                                RealT const a = abs(x(hom_index++));
                                if (a > biggest) biggest = a;
                            }
                            if (!(h > 0))
                                return RealT(std::numeric_limits<double>::infinity());
                            RealT const g = (h + biggest) / (h * h);   // (1 + |y/h|) / |h|
                            if (g > growth) growth = g;
                        }
                        else
                        {
                            hom_index += group_size;
                            if (growth < 1) growth = 1;   // passed through unchanged
                        }
                        break;
                    }
                    case VariableGroupType::Homogeneous:
                    {
                        hom_index += hom_variable_groups_[hom_group_counter++].size();
                        if (growth < 1) growth = 1;
                        break;
                    }
                    case VariableGroupType::Ungrouped:
                    {
                        ++hom_index;
                        if (growth < 1) growth = 1;
                        break;
                    }
                    default:
                    {
                        throw InternalError("unacceptable VariableGroupType in FIFOVariableOrdering");
                    }
                }
            }
            return growth;
        }


        /**
        \brief The point scaled to unit length in each patched variable group: its representative on
        the conjugate patch at itself.

        A projective point has no preferred scale, and a quantity measured at it -- a singular value of
        the Jacobian, say -- depends on the scale the point happens to have.  The patch fixes one, but a
        random patch fixes an arbitrary one, which can be nearly degenerate at the point (b2#645).  The
        unit representative is the one scale that does not depend on the patch: it is the point's
        rescaling onto the conjugate patch at itself (Patch::ConjugateAt), on which it has unit length
        in each group.

        Each homogenized affine group (its homogenizing coordinate and its variables) and each
        projective group is scaled by the reciprocal of its 2-norm; an affine group the system does not
        homogenize, and each ungrouped variable, is left as it is.  A group that is zero, which is no
        point of projective space, is left as it is too.

        \tparam T The point's number type.
        \param x The point, in this system's internal coordinates.
        \return The rescaled copy.
        */
        template<typename T>
        Vec<T> UnitRepresentative(Vec<T> const& x) const
        {
            if (x.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("UnitRepresentative: a point with the wrong number of coordinates");

            Vec<T> unit = x;
            ScaleGroupsToUnitLength(unit, true);
            return unit;
        }


        /**
        \brief The Jacobian of the system's functions with respect to the user's coordinates, at the
        user's version of a point.

        The derivative a user means by "the Jacobian of my system at my solution": the system's own
        functions (after any randomization, without the patch), differentiated with respect to the
        coordinates the user's point is written in.  For an affine group that the system homogenized,
        those are the group's own variables: the columns of its variables, evaluated with the
        homogenizing coordinate at 1 (where the homogenized functions are the user's), and without the
        homogenizing coordinate's column.  For a projective group the user's coordinates are themselves
        homogeneous, so they have no scale of their own: the group is taken at unit length and the
        conjugate patch's row for it is appended, which fixes the scale without depending on any
        patch.  An ungrouped variable, and an affine group the system does not homogenize, is its own
        column.

        So the matrix has one row per function plus one per projective group, and one column per
        coordinate of DehomogenizePoint(x).  It is meaningful only where the point is finite: at a
        point at infinity the user's coordinates do not exist (b2#653).

        \tparam T The point's number type.
        \param x The point, in this system's internal coordinates.
        \return The Jacobian in the user's coordinates.
        */
        template<typename T>
        Mat<T> JacobianInUserCoordinates(Vec<T> const& x) const
        {
            using std::conj;

            if (x.size()!=static_cast<Eigen::Index>(NumVariables()))
                throw InvalidArgument("JacobianInUserCoordinates: a point with the wrong number of coordinates");

            if (!have_ordering_)
                ConstructOrdering();

            // the user's point, lifted back with each homogenizing coordinate at 1, and each projective
            // group at unit length
            Vec<T> lifted = HomogenizePointFIFO(DehomogenizePoint(x));
            ScaleGroupsToUnitLength(lifted, false);
            Mat<T> const full = Jacobian(lifted);
            auto const num_functions = static_cast<Eigen::Index>(NumNaturalFunctions());

            Mat<T> user(num_functions + static_cast<Eigen::Index>(NumHomVariableGroups()),
                        static_cast<Eigen::Index>(NumNaturalVariables()));
            user.setZero();

            bool const is_homogenized = homogenizing_variables_.size()!=0;
            unsigned affine_group_counter = 0;
            unsigned hom_group_counter = 0;
            Eigen::Index internal = 0;  // column of `full`
            Eigen::Index column = 0;    // column of `user`
            Eigen::Index patch_row = num_functions;
            for (auto& iter : time_order_of_variable_groups_)
            {
                switch (iter){
                    case VariableGroupType::Affine:
                    {
                        auto const size = static_cast<Eigen::Index>(variable_groups_[affine_group_counter++].size());
                        if (is_homogenized)
                            ++internal;    // the homogenizing coordinate, held at 1
                        user.block(0, column, num_functions, size) = full.block(0, internal, num_functions, size);
                        internal += size;
                        column += size;
                        break;
                    }
                    case VariableGroupType::Homogeneous:
                    {
                        auto const size = static_cast<Eigen::Index>(hom_variable_groups_[hom_group_counter++].size());
                        user.block(0, column, num_functions, size) = full.block(0, internal, num_functions, size);
                        for (Eigen::Index k = 0; k < size; ++k)
                            user(patch_row, column + k) = conj(lifted(internal + k));
                        ++patch_row;
                        internal += size;
                        column += size;
                        break;
                    }
                    case VariableGroupType::Ungrouped:
                    {
                        user.block(0, column++, num_functions, 1) = full.block(0, internal++, num_functions, 1);
                        break;
                    }
                    default:
                    {
                        throw InternalError("unacceptable VariableGroupType in JacobianInUserCoordinates");
                    }
                }
            }
            return user;
        }


        /**
        \brief Is this point of mine finite, at the given threshold?

        The system owns the judgement, because the system is what knows which of its coordinates
        the question is about (see SetAuxiliaryVariableGroups).  Every caller supplies its own
        threshold and none of them re-derives the measurement: the tracker's path truncation, the
        endgame's `Security::max_norm` divergence test, and the solver's finite/infinite
        classification are the same question asked with three different amounts of patience.

        \tparam T The point's number type.
        \tparam R The threshold's number type.
        \param x The point, in this system's internal (homogenized, on-patch) coordinates.
        \param threshold The largest coordinate magnitude that still counts as finite.
        \return Whether the point is finite at that threshold.
        */
        template<typename T, typename R>
        bool IsFinite(Vec<T> const& x, R const& threshold) const
        {
            return InfinityNormOfDehomogenized(x) <= threshold;
        }


        /**
        \brief Is this point of mine real, at the given threshold?

        The companion to IsFinite, over the same coordinates, those that are not auxiliary.  A point
        whose only complex coordinate is an auxiliary one is real, which is the whole reason
        auxiliary coordinates exist (b2#403).

        The threshold is relative, the way an endpoint's accuracy is (ADR-0084): the point is real
        when its largest imaginary part is at most `threshold * max(1, size)`, the size being the
        largest magnitude among the same coordinates.  A real root of size S comes back with
        imaginary parts of about its relative accuracy times S, so an absolute threshold would call
        any large enough real root complex, however accurate (b2#637, ADR-0107).

        \tparam T The point's number type.
        \tparam R The threshold's number type.
        \param x The point, in this system's internal (homogenized, on-patch) coordinates.
        \param threshold The largest imaginary part that still counts as real, relative to
        max(1, the size of the point).
        \return Whether the point is real at that threshold.
        */
        template<typename T, typename R>
        bool IsReal(Vec<T> const& x, R const& threshold) const
        {
            using std::abs; using std::imag;
            using RealT = typename NumTraits<T>::Real;
            auto const d = DehomogenizePoint(x);
            RealT biggest_imaginary_part{0};
            RealT size{1};   // the floor of 1: below it the test is absolute
            for (Eigen::Index k{0}; k < d.size(); ++k)
                if (!CoordinateIsAuxiliary(static_cast<unsigned>(k)))
                {
                    RealT const i = abs(imag(d(k)));
                    if (i > biggest_imaginary_part) biggest_imaginary_part = i;
                    RealT const a = abs(d(k));
                    if (a > size) size = a;
                }
            return biggest_imaginary_part <= threshold * size;
        }


        /**
        \brief Declare whole variable groups auxiliary: excluded from every judgement about a point.

        An auxiliary coordinate is one this system carries for the construction's sake rather than
        for the answer's -- a null-vector block with its own patch, a slack coordinate -- so that
        its magnitude is not a quantity anybody chose.  Declaring it auxiliary says only that:
        leave it out of IsFinite and IsReal, and therefore out of path truncation, the endgame's
        divergence check, and the finite/real classification.  Bertini attaches no other meaning to
        it, and the coordinate is tracked, recorded and returned exactly as before.

        Which coordinates are auxiliary is part of the system's content identity: a system that
        says where to judge it is a different question than one that does not, because the tracker
        will truncate differently.  Making every coordinate auxiliary is refused -- a point with
        nothing to judge would be unconditionally finite and real.

        \param groups FIFO indices of the auxiliary variable groups; pass an empty vector for none.
        \throws std::out_of_range if a group index does not name a group.
        \throws std::runtime_error if it would leave no coordinate to judge.
        \see SetAuxiliaryCoordinates, IsFinite, IsReal
        */
        void SetAuxiliaryVariableGroups(std::vector<unsigned> groups);


        /**
        \brief Declare individual coordinates auxiliary, for a system whose grouping does not separate them.

        Indices into a point in USER coordinates (length NumNaturalVariables(), the FIFO group
        order) -- the coordinates as the author wrote them, not the internal homogenized ones, so
        an index survives Homogenize() and AutoPatch().  These are the union with whatever the
        auxiliary groups cover.

        \param coordinates Indices of the auxiliary coordinates; pass an empty vector for none.
        \throws std::out_of_range if an index is not a coordinate of this system.
        \throws std::runtime_error if it would leave no coordinate to judge.
        \see SetAuxiliaryVariableGroups, IsFinite, IsReal
        */
        void SetAuxiliaryCoordinates(std::vector<unsigned> coordinates);


        /// \brief The auxiliary variable groups, by FIFO index.
        std::vector<unsigned> const& AuxiliaryVariableGroups() const
        {
            return auxiliary_variable_groups_;
        }

        /// \brief The individually auxiliary coordinates, by index into a user-coordinate point.
        std::vector<unsigned> const& AuxiliaryCoordinates() const
        {
            return auxiliary_coordinates_;
        }

        /// \brief Whether this system has any auxiliary coordinates at all (the fast path: usually not).
        bool HaveAuxiliaryCoordinates() const
        {
            return !auxiliary_variable_groups_.empty() || !auxiliary_coordinates_.empty();
        }

        /**
        \brief Whether one coordinate of a user-coordinate point is auxiliary.

        \param index The coordinate's index within a point in user coordinates.
        \return Whether it is excluded from the judgements.
        */
        bool CoordinateIsAuxiliary(unsigned index) const;

        /// \brief How many of this system's user coordinates are auxiliary (a coordinate covered
        /// both by a group and individually counts once).
        size_t NumAuxiliaryCoordinates() const;


        /**
        \brief Take a point in user (dehomogenized) coordinates into this system's internal coordinates.

        Two steps: (1) insert the homogenizing coordinate, with value 1, for each affine
        variable group, per the FIFO variable ordering; (2) if the system is patched,
        rescale the result onto the patch.  The result is the projectively-identical
        point expressed in the coordinates the solver works in -- suitable for
        comparison with internal-coordinate solutions, or as a start point for further
        tracking re-using this system's patch.

        This is the inverse of DehomogenizePoint: DehomogenizePoint(HomogenizePoint(p)) == p.
        On an unhomogenized, unpatched system this is the identity.

        \tparam T the number-type.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

        \throws std::runtime_error, if there is a mismatch between the number of variables in the input point, and the number of natural variables of the system.
        */
        template<typename T>
        Vec<T> HomogenizePoint(Vec<T> const& x) const
            {

                if (x.size()!=static_cast<Eigen::Index>(NumNaturalVariables())){
                    std::stringstream message;
                    message << "homogenizing point with incorrect number of coordinates. input has ";
                    message << x.size();
                    message << " but system expects ";
                    message << NumNaturalVariables();
                    throw InvalidArgument(message.str());
                }

                if (!have_ordering_)
                    ConstructOrdering();

                auto x_homogenized = HomogenizePointFIFO(x);

                if (IsPatched())
                    RescalePointToFitPatchInPlace(x_homogenized);

                return x_homogenized;
            }




        /**
         \brief Get a function by its index, as a function-tree node.

         Indexes every row the system evaluates, in evaluation order: the functions as authored,
         then one patch equation per variable group if the system is patched.  Once a system is
         patched the patch is one of its functions -- it is a row of the vector an evaluation
         returns, and a row of the Jacobian -- so it is reachable here rather than being a thing
         the caller has to know about separately.  The count is NumTotalFunctions().

         Works for every block type: structured blocks (linear forms, products of linears,
         randomization, blend) are expanded to their node form on demand.

         \param index Which row, in [0, NumTotalFunctions()).
         \throws std::out_of_range If the index is past the end.
        */
        auto Function(unsigned index) const
        {
            auto fns = GetFunctions();
            if (index >= fns.size())
                throw std::out_of_range("System::Function index out of range");
            return fns[index];
        }


        /**
         \brief Get the functions as authored, as function-tree nodes, without the patch.

         Expands any structured block (so it agrees with NumNaturalFunctions(), even for systems
         built purely from a slice / start-system block).  For every row the system evaluates,
         patch included, use GetFunctions().
        */
        std::vector<Nd> GetNaturalFunctions() const
        {
            return NaturalFunctionsAsNodes();
        }


        /**
         \brief Get every row this system evaluates, as function-tree nodes.

         The functions as authored, then one patch equation per variable group when the system is
         patched -- the same rows, in the same order, that Eval returns values for.  Agrees with
         NumTotalFunctions() and with Function(i).
        */
        std::vector<Nd> GetFunctions() const
        {
            auto fns = NaturalFunctionsAsNodes();
            auto patches = PatchFunctionsAsNodes();
            fns.insert(fns.end(), patches.begin(), patches.end());
            return fns;
        }


        /**
         \brief The patch equations, as function-tree nodes: one per variable group, or none when
                the system is unpatched.

         The patch equation for group `ii` is `sum_jj c_jj * x_jj - 1`, over that group's variables
         in the system's variable ordering, which is exactly what the patch evaluates.
        */
        std::vector<Nd> PatchFunctionsAsNodes() const;


        /**
         \brief Append another system's functions to this one (issue #297).

         Syntactic sugar for ``AddFunctions(other.GetNaturalFunctions())`` -- handy for building a new
         system up from an existing one's equations (e.g. a critical-point system that starts from the
         original functions).  The functions are shared nodes, so the two systems' variables line up.

         \param other The system whose functions to copy in.
        */
        void CopyFunctions(System const& other)
        {
            AddFunctions(other.GetNaturalFunctions());
        }


        /**
         \brief The FIFO index (0-based) of a variable group -- its position in the canonical FIFO
         ordering (``time_order_of_variable_groups_``), across affine and projective groups together.

         Matches by variable-node identity, so pass a group whose variables are the system's own.  Throws
         if the group is not one of this system's groups.

         \param g The variable group to locate.
        */
        unsigned FIFOIndexOfGroup(VariableGroup const& g) const
        {
            unsigned affine_counter = 0, hom_counter = 0, fifo_i = 0;
            for (auto const& iter : time_order_of_variable_groups_)
            {
                bool match = false;
                switch (iter)
                {
                    case VariableGroupType::Affine:      match = (variable_groups_[affine_counter++] == g); break;
                    case VariableGroupType::Homogeneous: match = (hom_variable_groups_[hom_counter++] == g); break;
                    case VariableGroupType::Ungrouped:   break;
                    default: throw InternalError("unacceptable VariableGroupType in FIFOIndexOfGroup");
                }
                if (match)
                    return fifo_i;
                ++fifo_i;
            }
            throw InvalidArgument("FIFOIndexOfGroup: the given variable group is not a group of this system");
        }


        /**
         \brief Project a user-coordinate point onto one variable group: return just that group's
         coordinates.

         The point is in user (dehomogenized) coordinates -- length ``NumNaturalVariables()``, laid out in
         the FIFO group order.  Each group occupies a contiguous slice; this returns the slice for the
         group at FIFO position \p group_fifo_index.  Affine groups return their (dehomogenized) affine
         coordinates; **projective groups are returned as-is -- their coordinates are not dehomogenized**.
         Handy for an augmented system (critical points, deflation) where only one group's coordinates
         matter.

         \tparam T the point's number type (complex_dbl or complex_mp).
         \param user_point The point, in user coordinates.
         \param group_fifo_index The FIFO position of the group to extract (see FIFOIndexOfGroup).
        */
        template<typename T>
        Vec<T> CoordinatesRestrictedToGroup(Vec<T> const& user_point, unsigned group_fifo_index) const
        {
            auto const span = SpanOfGroup(group_fifo_index);
            if (span.first + span.second > static_cast<unsigned>(user_point.size()))
                throw InvalidArgument("CoordinatesRestrictedToGroup: point is shorter than the system's variable structure implies");
            return user_point.segment(span.first, span.second);
        }


        /**
         \brief Where one variable group sits in a user-coordinate point: (offset, size).

         The FIFO layout of a point in user coordinates -- each group a contiguous slice, in time
         order.  Shared by CoordinatesRestrictedToGroup and by the auxiliary coordinates, so both agree
         about where a group begins without either one re-deriving the layout.

         \param group_fifo_index The FIFO position of the group (see FIFOIndexOfGroup).
         \return The group's (offset, size) within a user-coordinate point.
        */
        std::pair<unsigned, unsigned> SpanOfGroup(unsigned group_fifo_index) const
        {
            unsigned affine_counter = 0, hom_counter = 0, fifo_i = 0, offset = 0;
            for (auto const& iter : time_order_of_variable_groups_)
            {
                unsigned group_size;
                switch (iter)
                {
                    case VariableGroupType::Affine:      group_size = static_cast<unsigned>(variable_groups_[affine_counter++].size()); break;
                    case VariableGroupType::Homogeneous: group_size = static_cast<unsigned>(hom_variable_groups_[hom_counter++].size()); break;
                    case VariableGroupType::Ungrouped:   group_size = 1; break;
                    default: throw InternalError("unacceptable VariableGroupType in SpanOfGroup");
                }
                if (fifo_i == group_fifo_index)
                    return {offset, group_size};
                offset += group_size;
                ++fifo_i;
            }
            throw std::out_of_range("SpanOfGroup: group index out of range");
        }



        /**
         Get the affine variable groups in the problem.
        */
        auto VariableGroups() const
        {
            return variable_groups_;
        }

        /**
         Get the homogeneous (projective) variable groups in the problem.
        */
        auto HomVariableGroups() const
        {
            return hom_variable_groups_;
        }


        /// \brief Get the system's path variable node (the raw stored pointer; may be null if unset).
        const Var& PathVariable() const
        {
            return path_variable_;
        }


        /**
         \brief Get the space derivatives

         These are as computed using the Derivatives method, not Jacobian nodes.  They are stored in column-major order, so stride over variables first.

         ```
         for (int jj = 0; jj < num_vars; ++jj)
            for (int ii = 0; ii < num_functions; ++ii)
                space_derivatives_[ii+jj*num_functions] = functions_[ii]->Differentiate(vars[jj]);
         ```
         */
        std::vector< Nd > GetSpaceDerivatives() const;

        /**
         \brief Get the time derivatives of all functions

         These are as computed using the Derivatives method, not Jacobian nodes.  Stored in order of functions.
         */
        std::vector< Nd > GetTimeDerivatives() const;


        //////////////////////
        //
        //  Functions involving coefficients of the system
        //
        ///////////////////////


        /**
        Compute an estimate of an upper bound of the absolute values of the coefficients in the system.

        The estimate is the largest absolute value among the functions and the Jacobian at a
        random point whose coordinates have modulus one.  A system with a path variable is
        evaluated there at five real times, 1, 3/4, 1/2, 1/4 and 0, and the largest value is
        used: a homotopy's coefficients change along the path, and a parameter under a gamma
        leaves the segment between its two values, so the two ends alone can miss the largest.
        Every parameter must have a value.

        \param num_evaluations The number of random points to do this at.  Default is 1.
        \returns An upper bound on the absolute values of the coefficients.
        */
        template <typename NumT>
        typename Eigen::NumTraits<NumT>::Real CoefficientBound(unsigned num_evaluations = 1) const;



        /**
         \brief Compute an upper bound on the degree of the system.

         This number will be wrong if the system is non-polynomial, because degree for non-polynomial systems is not defined.
         */
        int DegreeBound() const;

        /**
         \brief Get the degrees of the functions in the system, with respect to all variables.

         \return A vector containing the degrees of the functions.  Negative numbers indicate the function is non-polynomial.
        */
         std::vector<int> Degrees() const;

         /**
         \brief Get the degrees of the functions in the system, with respect to a group of variables.

         \return A vector containing the degrees of the functions.  Negative numbers indicate the function is non-polynomial.
         \param vars A group of variables with respect to which you wish to compute degrees.  Needs not be a group with respect to the system.
        */
         std::vector<int> Degrees(VariableGroup const& vars) const;

        /**
         \brief Sort the functions so they are in DEcreasing order by degree
        */
        void ReorderFunctionsByDegreeDecreasing();


        /**
         \brief Sort the functions so they are in INcreasing order by degree
        */
        void ReorderFunctionsByDegreeIncreasing();





        /////////////
        //
        //  Functions regarding patches.
        //
        //////////////





        /**
        \brief Let the system patch itself by the selected variable ordering, using the current variable groups.

        Homogeneous variable groups and affine variable groups will be supplied a patch equation.  Ungrouped variables will not.

        \todo Add example code for how to use this function.
        */
        void AutoPatch()
        {
            AutoPatchFIFO();
        }

        /**
        \brief Copy the patches from another system into this one.
        */
        void CopyPatches(System const& other);


        /// \brief Get a copy of the system's patch.
        Patch GetPatch() const
        {
            return patch_;
        }

        /**
        \brief Replace the patch of a patched system by another on the same variable groups.

        The endgame does this on a copy of the homotopy of its own, to track on the conjugate patch at
        the path's boundary point (b2#651); a patch is part of a system's identity, so a sealed system
        refuses.

        \param patch The new patch.  Its variable groups must be the current patch's.
        \throws InvalidOperation If the system is not patched (it has no patch to replace).
        \throws InvalidArgument If the patch's variable groups differ from the system's.
        */
        void SetPatch(Patch const& patch)
        {
            ThrowIfSealed("SetPatch");
            if (!IsPatched())
                throw InvalidOperation("SetPatch: the system is not patched, so it has no patch to replace");
            if (patch.VariableGroupSizes() != patch_.VariableGroupSizes())
                throw InvalidArgument("SetPatch: the patch's variable groups differ from the system's");
            patch_ = patch;
        }

        /**
        \brief The conjugate patch at a point of this patched system (Patch::ConjugateAt over its groups).

        \tparam T The point's number type.
        \param x The point, in the system's internal coordinates.
        \return The patch on which `x`, rescaled to fit it, has unit length in each group.
        \throws InvalidOperation If the system is not patched.
        */
        template<typename T>
        Patch ConjugatePatchAt(Vec<T> const& x) const
        {
            if (!IsPatched())
                throw InvalidOperation("ConjugatePatchAt: the system is not patched");
            return Patch::ConjugateAt(patch_.VariableGroupSizes(), x);
        }

        /**
        \brief Query whether a system is patched.
        */
        bool IsPatched() const
        {
            return is_patched_;
        }


        /// \brief Rescale a point so it lies on the system's patch, returning the rescaled copy.
        /// \tparam T The number type.
        /// \param x The point to rescale.
        /// \return The rescaled point.
        template <typename T>
        Vec<T> RescalePointToFitPatch(Vec<T> const& x) const
        {
            return patch_.RescalePoint(x);
        }


        /// \brief Rescale a point in place so it lies on the system's patch.
        /// \tparam T The number type.
        /// \param[in,out] x The point to rescale.
        template<typename T>
        void RescalePointToFitPatchInPlace(Vec<T> & x) const
        {
            patch_.RescalePointToFitInPlace(x);
        }
        /**
        \brief Human-facing description of the system, block by block.

        Each block describes the rows it owns (labelled `f_k` in function-vector order).  `verbose ==
        false` (the default, used by `operator<<` / Python `str`) shows placeholder symbols for the
        structured blocks' matrices/coefficients; `verbose == true` reveals the actual numbers and the
        underlying functions of randomization / blend blocks.  This is for reading, not re-parsing.
        */
        void Describe(std::ostream& out, bool verbose = false) const;

        /**
         \brief Overloaded operator for printing to an arbirtary out stream.
         */
        friend std::ostream& operator <<(std::ostream& out, const System & s);


        /**
         \brief Clear the entire structure of variables in a system.  Reconstructing it is up to you.
        */
        void ClearVariables();






        /**
         \brief Copy the entire structure of variables from within one system to another.

          This copies everything -- ungrouped variables, variable groups, homogenizing variables, the path variable, the ordering of the variables.

          \param other Another system from which to copy the variable structure.

          This operation does NOT affect the functions in any way.  It is up to the user to make the functions actually depend on these variables.
        */
        void CopyVariableStructure(System const& other);

        // The Please/Dont AssumeUniformPrecision family was removed: the setter had
        // ignored its argument (always storing false) for ages, so the early-out it was
        // meant to enable was dead code, and skipping the propagation is unsound anyway.
        // A System no longer carries a precision at all, and there is nothing to fan out
        // (ADR-0057): every evaluable type self-aligns to the point it is handed.

        /**
        \brief Simplify the functions contained in the system.

        \note This may change any nodes on which the system depends.
        */
        void SimplifyFunctions();

        /**
        \brief Simplify the derivatives / jacobian / etc contained in the system.

        \note This may change any nodes on which the system depends.
        */
        void SimplifyDerivatives() const;

        /**
        \brief Simplify as many aspects of the system as possible.

        \note This may change any nodes on which the system depends.
        */
        void Simplify();





        /**
        \brief Add two systems together.

        \throws std::runtime_error, if the systems are not of compatible size -- either in number of functions, or variables.  Does not check the structure of the variables, just the numbers.

        \throws std::runtime_error, if the patches are not compatible.  The patches must be either the same, absent, or present in one system.  They propagate to the resulting system.
        */
        System& operator+=(System const& rhs);

        /**
        \brief Add two systems together.

        \throws std::runtime_error, if the systems are not of compatible size -- either in number of functions, or variables.  Does not check the structure of the variables, just the numbers.

        \see The += operator for System also.
        */
        friend const System operator+(System lhs, System const& rhs);

        /**
        \brief Multiply a system by an arbitrary node.

        Can be used for defining a coupling of a target and start system through a path variable.  Does not affect path variable declaration, or anything else.  It is up to you to ensure the system depends on this node properly.
        */
        System& operator*=(Nd const& N);

        /**
        \brief Multiply a system by an arbitrary node.

        Can be used for defining a coupling of a target and start system through a path variable.  Does not affect path variable declaration, or anything else.  It is up to you to ensure the system depends on this node properly.
        */
        friend const System operator*(System s, Nd const&  N);

        /**
        \brief Multiply a system by an arbitrary node.

        Can be used for defining a coupling of a target and start system through a path variable.  Does not affect path variable declaration, or anything else.  It is up to you to ensure the system depends on this node properly.
        */
        friend const System operator*(Nd const&  N, System const& s);
    private:

        /// Shared back end of the Randomize overloads: given the overdetermined operand (already a
        /// copy, sorted or not) and a finished coefficient matrix, compute the per-row target
        /// multidegrees, build the RandomizationBlock, and return a new system carrying it.
        System AssembleRandomized(std::shared_ptr<System> operand, Mat<complex_mp> coefficients) const;

        /// Build the `codimension` x N coefficient matrix for the auto Randomize paths, sorting the
        /// operand's functions by descending degree (single affine group) so the `codimension`
        /// largest-degree functions occupy the identity block, then filling the random tail; for
        /// several variable groups a dense conjugate-orthonormal matrix is drawn instead.  Mutates
        /// the operand's function order in the single-group case (the operand is a private copy).
        /// \param operand The copied system whose natural functions are being combined.
        /// \param codimension The number of rows (randomized functions) to produce.
        /// \return The `codimension` x N randomization matrix.
        Mat<complex_mp> BuildRandomizationMatrix(std::shared_ptr<System> operand, std::size_t codimension) const;

        /**
        \brief Get the sizes according to the FIFO ordering.
        */
        std::vector<unsigned> VariableGroupSizesFIFO() const;


        /**
        \brief Set up patches automatically for a system using the FIFO ordering.
        */
        void AutoPatchFIFO();



        /**
        \brief Dehomogenize a point according to the FIFO variable ordering.

        \tparam T the number-type for return.  Probably complex_dbl=std::complex<double>, or complex_mp=bertini::complex_mp.

        \see FIFOVariableOrdering
        */
        template<typename T>
        Vec<T> DehomogenizePointFIFO(Vec<T> const& x) const
        {
            #ifndef BERTINI_DISABLE_ASSERTS
            assert(homogenizing_variables_.size()==0 || homogenizing_variables_.size()==NumVariableGroups() && "must have either 0 homogenizing variables, or the number of homogenizing variables must match the number of affine variable groups.");
            #endif

            bool is_homogenized = homogenizing_variables_.size()!=0;
            Vec<T> x_dehomogenized(NumNaturalVariables());

            unsigned affine_group_counter = 0;
            unsigned hom_group_counter = 0;

            unsigned hom_index = 0; // index into x, the point we are dehomogenizing
            unsigned dehom_index = 0; // index into x_dehomogenized, the point we are computing

            for (auto& iter : time_order_of_variable_groups_)
            {
                switch (iter){
                    case VariableGroupType::Affine:
                    {
                        if (is_homogenized)
                        {
                            auto h = x(hom_index++);
                            for (unsigned ii = 0; ii < variable_groups_[affine_group_counter].size(); ++ii)
                                x_dehomogenized(dehom_index++) = x(hom_index++) / h;
                            affine_group_counter++;
                        }
                        else
                        {
                            for (unsigned ii = 0; ii < variable_groups_[affine_group_counter].size(); ++ii)
                                x_dehomogenized(dehom_index++) = x(hom_index++);
                            affine_group_counter++;
                        }
                        break;
                    }
                    case VariableGroupType::Homogeneous:
                    {
                        for (unsigned ii = 0; ii < hom_variable_groups_[hom_group_counter].size(); ++ii)
                            x_dehomogenized(dehom_index++) = x(hom_index++);
                        hom_group_counter++; // was missing; mattered only for multiple hom groups of differing sizes
                        break;
                    }
                    case VariableGroupType::Ungrouped:
                    {
                        x_dehomogenized(dehom_index++) = x(hom_index++);
                        break;
                    }
                    default:
                    {
                        throw InternalError("unacceptable VariableGroupType in FIFOVariableOrdering");
                    }
                }
            }

            return x_dehomogenized;
        }


        /**
        \brief Scale each projective group of a point in internal coordinates, and optionally each
        homogenized affine group (with its homogenizing coordinate), to unit 2-norm, in place.

        An affine group the system does not homogenize, an ungrouped variable, and a group that is
        zero are left as they are.

        \tparam T The point's number type.
        \param[in,out] x The point.
        \param include_affine Whether to scale the homogenized affine groups too.
        */
        template<typename T>
        void ScaleGroupsToUnitLength(Vec<T> & x, bool include_affine) const
        {
            using std::real; using std::imag; using std::sqrt;
            using RealT = typename NumTraits<T>::Real;

            if (!have_ordering_)
                ConstructOrdering();

            auto scale = [&x](Eigen::Index start, Eigen::Index size)
            {
                RealT squared{0};
                for (Eigen::Index k = start; k < start + size; ++k)
                {
                    RealT const re = real(x(k)), im = imag(x(k));
                    squared += re*re + im*im;
                }
                if (!(squared > 0))
                    return;
                RealT const length = sqrt(squared);
                for (Eigen::Index k = start; k < start + size; ++k)
                    x(k) /= length;
            };

            bool const is_homogenized = homogenizing_variables_.size()!=0;
            unsigned affine_group_counter = 0;
            unsigned hom_group_counter = 0;
            Eigen::Index index = 0;
            for (auto& iter : time_order_of_variable_groups_)
            {
                switch (iter){
                    case VariableGroupType::Affine:
                    {
                        auto const size = static_cast<Eigen::Index>(variable_groups_[affine_group_counter++].size());
                        if (is_homogenized)
                        {
                            if (include_affine)
                                scale(index, size + 1);
                            index += size + 1;
                        }
                        else
                            index += size;
                        break;
                    }
                    case VariableGroupType::Homogeneous:
                    {
                        auto const size = static_cast<Eigen::Index>(hom_variable_groups_[hom_group_counter++].size());
                        scale(index, size);
                        index += size;
                        break;
                    }
                    case VariableGroupType::Ungrouped:
                    {
                        ++index;
                        break;
                    }
                    default:
                    {
                        throw InternalError("unacceptable VariableGroupType in ScaleGroupsToUnitLength");
                    }
                }
            }
        }


        /**
        \brief FIFO-ordering implementation of HomogenizePoint's first step: insert
        the homogenizing coordinate, with value 1, at each affine group's slot.
        Homogeneous groups and ungrouped variables pass through.  Patch rescaling is
        the caller's job.
        */
        template<typename T>
        Vec<T> HomogenizePointFIFO(Vec<T> const& x) const
        {
            #ifndef BERTINI_DISABLE_ASSERTS
            assert(homogenizing_variables_.size()==0 || homogenizing_variables_.size()==NumVariableGroups() && "must have either 0 homogenizing variables, or the number of homogenizing variables must match the number of affine variable groups.");
            #endif

            bool is_homogenized = homogenizing_variables_.size()!=0;
            if (!is_homogenized)
                return x;

            Vec<T> x_homogenized(NumVariables());

            unsigned affine_group_counter = 0;
            unsigned hom_group_counter = 0;

            unsigned dehom_index = 0; // index into x, the user-coordinates point
            unsigned hom_index = 0; // index into x_homogenized, the point we are computing

            for (auto& iter : time_order_of_variable_groups_)
            {
                switch (iter){
                    case VariableGroupType::Affine:
                    {
                        x_homogenized(hom_index++) = T(1);
                        for (unsigned ii = 0; ii < variable_groups_[affine_group_counter].size(); ++ii)
                            x_homogenized(hom_index++) = x(dehom_index++);
                        affine_group_counter++;
                        break;
                    }
                    case VariableGroupType::Homogeneous:
                    {
                        for (unsigned ii = 0; ii < hom_variable_groups_[hom_group_counter].size(); ++ii)
                            x_homogenized(hom_index++) = x(dehom_index++);
                        hom_group_counter++;
                        break;
                    }
                    case VariableGroupType::Ungrouped:
                    {
                        x_homogenized(hom_index++) = x(dehom_index++);
                        break;
                    }
                    default:
                    {
                        throw InternalError("unacceptable VariableGroupType in HomogenizePointFIFO");
                    }
                }
            }

            return x_homogenized;
        }

        // --- the System's polynomial block (its functions live here after the fold) ---

        /// Get the System's PolynomialBlock, creating an (empty) one in blocks_ if none exists.
        blocks::PolynomialBlock& PolyBlock()
        {
            for (auto& b : blocks_)
                if (auto* p = std::get_if<blocks::PolynomialBlock>(&b))
                    return *p;
            blocks_.emplace_back(blocks::PolynomialBlock{});
            return std::get<blocks::PolynomialBlock>(blocks_.back());
        }

        /// Find the System's PolynomialBlock, or nullptr if it has none (e.g. a pure
        /// structured system, or a freshly-constructed one with no functions yet).
        blocks::PolynomialBlock const* PolyBlockPtr() const
        {
            for (auto const& b : blocks_)
                if (auto* p = std::get_if<blocks::PolynomialBlock>(&b))
                    return p;
            return nullptr;
        }

        /// The polynomial block's functions (an empty list if there is no polynomial block).
        std::vector<Nd> const& PolyFunctions() const
        {
            static const std::vector<Nd> none;
            auto* p = PolyBlockPtr();
            return p ? p->Functions() : none;
        }

        /// Mark the blocks as needing (re)differentiation after a structural change.
        void InvalidateDifferentiation() const
        {
            is_differentiated_ = false;
            if (auto* p = PolyBlockPtr())
                p->Invalidate();
        }

        /// Push the System-owned context (variable ordering, path variable, auto-simplify) into
        /// the PolynomialBlock before it differentiates/evaluates.  The block's setters are
        /// idempotent (they only invalidate on real change), so this is safe to call repeatedly.
        void SyncPolyBlock() const
        {
            if (auto* p = PolyBlockPtr())
            {
                p->SetVariableOrdering(Variables());
                if (have_path_variable_) p->SetPathVariable(path_variable_);
                else                     p->ClearPathVariable();
                p->SetParameters(parameters_);
                PushParameterValuesToPolyBlock();
            }
        }

        /// Hand the parameter values to the polynomial block, whose compiled program reads them,
        /// once every parameter symbol has one.  A slice is not asked about: its coefficients are
        /// in its own block, which the compiled program does not read.
        void PushParameterValuesToPolyBlock() const
        {
            if (parameters_.empty() || num_parameters_without_a_value_ != 0)
                return;
            if (auto* p = PolyBlockPtr())
                p->SetParameterValues(parameter_values_);
        }

        /// The role a variable has in this system, in words for an error message; empty if it has none.
        std::string Role(Var const& v) const;

        /// Where a variable is among the parameters, or NumParameters() if it is not one.
        size_t ParameterIndex(Var const& v) const;

        /// Refuse a name for a block that a block or a variable of this system already has.
        void RefuseABlockNameInUse(std::string const& name, std::string const& operation) const;

        /// Refuse to add a variable whose name one of this system's blocks has.
        void RefuseAVariableNamedAsABlock(Var const& v, std::string const& operation) const;

        /// The linear-forms block that is the slice a handle stands for, or null.
        blocks::LinearFormsBlock* SliceBlock(SliceValuedParameter const& parameter);

        /// The linear-forms block that is the slice a handle stands for, or null.
        blocks::LinearFormsBlock const* SliceBlock(SliceValuedParameter const& parameter) const;

        /// A slice's block as this system holds one: as written if the system is not
        /// homogenized, with the constant terms folded onto the homogenizing variable if it is.
        blocks::LinearFormsBlock BlockOfASlice(Slice const& slice, std::string const& operation) const;

        /// The variables a slice of this system is written over: the user's.
        VariableGroup VariablesOfASlice() const;

        /// Take the parameter role from every parameter symbol, with the values they had.  A
        /// parameter homotopy does this to its copy of a family, whose symbols it replaces.
        void ForgetParameters();

        /// A slice block's coefficients over the user's variables, the constant terms in the
        /// trailing column, whether or not this system folded them onto a homogenizing variable.
        Mat<complex_mp> SliceCoefficientsInUserCoordinates(blocks::LinearFormsBlock const& block) const;

        /// One block's functions as expression nodes, appended to a list.
        void AppendBlockAsNodes(Block const& block, std::vector<Nd>& out) const;

        /// What Homogenize remembers of the functions as they were written: every function as a
        /// node, with a placeholder for each row of a slice.  A slice's rows are not remembered,
        /// since its value changes; NaturalFunctionsInUserCoordinates writes them from the value
        /// the slice has when it is asked.
        std::vector<Nd> FunctionsRememberedBeforeHomogenizing() const;

        /// Refuse to evaluate a system one of whose parameters has no value, naming the parameter.
        void RequireEveryParameterValue() const;

        /// Refuse a system one of whose functions mentions a variable that has no role in it: not
        /// in a variable group, not ungrouped, not a homogenizing variable, not the path variable
        /// and not a parameter.  It is not asked when a function is added, since functions and
        /// variables are added in any order; BlocksOfTheWholeSystem asks it.
        void RequireEveryVariableHasARole() const;

        /// The blocks, for a function that reads the system as a whole: its degrees, whether it is
        /// polynomial or homogeneous, differentiating it and so compiling it.  Taking the blocks
        /// from here is what checks that every variable has a role, so such a function has no
        /// check of its own to remember.  A function that only adds to or copies the blocks uses
        /// blocks_ itself.
        std::vector<Block> const& BlocksOfTheWholeSystem() const
        {
            RequireEveryVariableHasARole();
            return blocks_;
        }

        /**
         Puts together the ordering of variables, and stores it internally.
        */
        void ConstructOrdering() const;

        /// \brief The current path-variable value as type T (zero if no path variable).
        template <typename T>
        T CurrentPathValue() const
        {
            if (have_path_variable_)
                return std::get<T>(current_path_value_);
            return T(0);
        }

        /// \brief Force a block-path evaluation result to the system's working precision.
        ///
        /// A block evaluates correctly at its working precision, but the *result* container
        /// (function values / Jacobian / time derivative) is allocated by the caller, often at
        /// whatever the ambient DefaultPrecision happens to be, and Eigen's coefficient-wise
        /// assignment into it preserves the destination entry's precision.  So writing a
        /// 20-digit block value into a result entry that was allocated at, say,
        /// MaxPrecisionAllowed leaves a 20-digit value carried at 1000-digit precision.  The
        /// adaptive tracker then propagates that over-precise value as the path point.  (That
        /// used to make the next SetVariables THROW; since ADR-0057 it aligns instead, but the
        /// contract below is still worth honoring -- results should come out at the precision
        /// they were computed at, not at whatever the caller's buffer was allocated at.)  Coercing the
        /// whole result to the staged point's precision here makes a block-composed System honor the contract that
        /// its evaluations come out at its working precision, exactly as the SLP path does.
        /// No-op for double (which carries no precision).
        template <typename Derived>
        void CoerceBlockOutputPrecision(Eigen::MatrixBase<Derived>& result) const
        {
            using Scalar = typename Derived::Scalar;
            if constexpr (IsVariablePrecision<Scalar>::value)
            {
                using bertini::Precision;
                // the working precision IS the staged point's -- derived, not stored (ADR-0057).
                // The staged point of the result's own type: an interval result follows the staged
                // interval point, and only its working precision is set (an enclosure is not rounded).
                auto const& staged = std::get<Vec<Scalar> >(current_variable_values_);
                const unsigned digits = staged.size() ? Precision(staged) : DefaultPrecision();
                if constexpr (IsInterval<Scalar>::value)
                    WorkingPrecision(result, digits);
                else
                    Precision(result, digits);
            }
        }

        /// \brief Do \p work with the thread's precision at the staged point's, and put the thread's
        /// precision back afterwards (#572).
        ///
        /// An evaluation runs at the precision of the point it is handed, and everything it makes
        /// on the way (a block's temporaries, the patch's, the result's entries) is made at that
        /// precision.  That is the evaluation's business and not the caller's: the precision new
        /// numbers get on this thread is, after the evaluation, what it was before.  Nothing for
        /// double, which has no precision.
        template <typename T, typename Work>
        void AtStagedPrecision(Work&& work) const
        {
            if constexpr (!IsVariablePrecision<T>::value)
                work();
            else
            {
                using bertini::Precision;
                auto const& staged = std::get<Vec<T> >(current_variable_values_);
                const ScopedThreadPrecision working_precision(staged.size() ? Precision(staged) : ThreadPrecision());
                work();
            }
        }

        /// \brief Refuse to evaluate at "the point already set" when none has been set in number type T.
        ///
        /// The evaluation forms that take no point use the one staged by SetVariables (or by an
        /// evaluation that was given one), and each number type has its own.  Without this check
        /// a call with nothing staged in T read past the end of an empty vector.
        template <typename T>
        void RequireStagedPoint() const
        {
            if (std::get<Vec<T> >(current_variable_values_).size() != static_cast<Eigen::Index>(NumVariables()))
                throw InvalidOperation("no point has been set for this number type: pass the variable values to the evaluation, or call SetVariables first");
            // every evaluation passes through here, so this is also where a family that is not
            // yet a member is refused
            if (num_parameters_without_a_value_ != 0)
                RequireEveryParameterValue();
        }

        /// \brief Refuse to evaluate a block over an interval type it does not evaluate over.
        template <typename B>
        [[noreturn]] static void ThrowBlockNotOverIntervals(B const& b)
        {
            throw NotSupported(std::string("interval evaluation is not yet supported for a ")
                + std::string(B::kind) + " block");
        }

        /// \brief Whether evaluating block type B over number type T must be refused: T is an
        /// interval type and B has not opted in (blocks::EvaluatesOverIntervals).
        template <typename T, typename B>
        static constexpr bool refuses_v = IsInterval<T>::value && !blocks::EvaluatesOverIntervals<B>::value;

        /// \brief Evaluate the blocks' function values into the leading (natural) rows.
        template <typename T>
        void EvalBlocksInPlace(Vec<T>& function_values) const
        {
            const auto& vars = std::get<Vec<T> >(current_variable_values_);
            const T t = CurrentPathValue<T>();
            Eigen::Index row = 0;
            for (auto const& blk : blocks_)
                std::visit([&](auto const& b){
                    const Eigen::Index n = static_cast<Eigen::Index>(b.NumFunctions());
                    if constexpr (refuses_v<T, std::decay_t<decltype(b)>>)
                        ThrowBlockNotOverIntervals(b);
                    else
                        b.template EvalInPlace<T>(function_values.segment(row, n), vars, t);
                    row += n;
                }, blk);
        }

        /// \brief Evaluate the blocks' Jacobian into the leading rows of J.
        template <typename T>
        void JacobianBlocksInPlace(Mat<T>& J) const
        {
            const auto& vars = std::get<Vec<T> >(current_variable_values_);
            const T t = CurrentPathValue<T>();
            Eigen::Index row = 0;
            for (auto const& blk : blocks_)
                std::visit([&](auto const& b){
                    const Eigen::Index n = static_cast<Eigen::Index>(b.NumFunctions());
                    // Each block writes straight into its rows of J: a block's Eigen::Ref<Mat<T>>
                    // binds to them through its outer stride (rows of a column-major matrix are not
                    // contiguous), and every block writes all of its entries.  A temporary here
                    // cost an allocation, a zero fill and a copy of every entry, per evaluation.
                    if constexpr (refuses_v<T, std::decay_t<decltype(b)>>)
                        ThrowBlockNotOverIntervals(b);
                    else
                        b.template JacobianInPlace<T>(J.block(row, 0, n, J.cols()), vars, t);
                    row += n;
                }, blk);
        }

        /// \brief Evaluate the blocks' time-derivative into the leading rows.
        template <typename T>
        void TimeDerivBlocksInPlace(Vec<T>& ds_dt) const
        {
            const auto& vars = std::get<Vec<T> >(current_variable_values_);
            const T t = CurrentPathValue<T>();
            Eigen::Index row = 0;
            for (auto const& blk : blocks_)
                std::visit([&](auto const& b){
                    const Eigen::Index n = static_cast<Eigen::Index>(b.NumFunctions());
                    if constexpr (refuses_v<T, std::decay_t<decltype(b)>>)
                        ThrowBlockNotOverIntervals(b);
                    else
                        b.template TimeDerivInPlace<T>(ds_dt.segment(row, n), vars, t);
                    row += n;
                }, blk);
        }


        // Append this system's canonical encoding to `out`, sharing `ctx` so operand systems
        // (randomization / blend) and cross-function node sharing back-reference deterministically
        // within one encoding unit.  The public CanonicalEncodingText() wraps this with a fresh
        // context; the recursion for operand systems passes the same one.  (ADR-0042)
        // `with_parameter_values` false leaves every parameter's value out, here and in operand
        // systems: the encoding of the family this system is a member of.
        void EncodeCanonical(std::ostream& out, node::EncodingContext& ctx, bool with_parameter_values = true) const;

        // Read this system's canonical encoding from `cursor` (the inverse of EncodeCanonical,
        // section by section), sharing `ctx` so back-references into operand systems resolve
        // the way the encoder numbered them.  Replaces this system's content wholesale.
        // `is_without_parameter_values` true reads what EncodeCanonical writes with
        // `with_parameter_values` false, and refuses a value anywhere in it.
        void DecodeCanonicalFrom(node::DecodingCursor& cursor, node::DecodingContext& ctx,
                                 bool is_without_parameter_values = false);

        // Guard for structural mutators: throws std::logic_error naming `operation` if the
        // system is sealed (ADR-0042).  First line of every structural mutator.
        void ThrowIfSealed(char const* operation) const;

        bool is_sealed_ = false; ///< Sealed against structural mutation (ADR-0042).  Copies are unsealed; serialization round-trips the flag.
        mutable std::optional<detail::Digest256> sealed_digest_; ///< The digest memoized at Seal() (recomputed on demand after deserialization).  Not serialized.

        VariableGroup ungrouped_variables_; ///< ungrouped variable nodes.  Not in an affine variable group, not in a projective group.  Just hanging out, being a variable.
        std::vector< VariableGroup > variable_groups_; ///< Affine variable groups.  When system is homogenized, will have a corresponding homogenizing variable.
        std::vector< VariableGroup > hom_variable_groups_; ///< Homogeneous or projective variable groups.  System SHOULD be homogeneous with respect to these.

        VariableGroup homogenizing_variables_; ///< homogenizing variables for the variable_groups.

        std::vector<unsigned> auxiliary_variable_groups_; ///< FIFO indices of the auxiliary variable groups: left out of IsFinite and IsReal, and so out of path truncation, the endgame's divergence check, and the finite/real classification.  Empty = none.
        std::vector<unsigned> auxiliary_coordinates_; ///< Indices, into a point in user coordinates, of individually auxiliary coordinates.  Unioned with whatever the auxiliary groups cover.  Empty = none.

        std::vector<Nd> pre_homogenization_functions_; ///< The system's functions as expression nodes, snapshotted just before the first Homogenize().  Empty until/unless the system is homogenized.  Used by SymbolicJacobian(usercoordinates=true) so the user-coordinate Jacobian of a homogenized system carries no homogenizing variables.  (Distinct from the polynomial block's GetNaturalFunctions(), which means "this block's own functions vs. structured-block expansions".)


        bool have_path_variable_ = false; ///< Whether we have the variable or not.
        Var path_variable_; ///< the single path variable for this system.  Sometimes called time.

        VariableGroup parameters_; ///< The variables that have the parameter role: inputs of the system that are not solved for.
        std::vector<ExactNumber> parameter_values_; ///< The parameters' values, each held exactly, in the order of parameters_.  An entry is meaningful only where parameter_has_value_ says so.
        std::vector<char> parameter_has_value_; ///< Whether each parameter has a value, in the order of parameters_ (char, not bool, so it archives as a plain vector).
        size_t num_parameters_without_a_value_ = 0; ///< How many parameters have no value yet: zero for a system that can be evaluated.

        // The polynomial path -- functions_, subfunctions_, constant_subfunctions_, their
        // derivatives, the SLP, and eval_method_ -- has been folded into a
        // blocks::PolynomialBlock held in blocks_ (see PolyBlock()/PolyBlockPtr()).  The System
        // is now a thin orchestrator over blocks + variable groups + patch.

        class Patch patch_; ///< Patch on the variable groups.  Assumed to be in the same order as the time_order_of_variable_groups_ if the system uses FIFO ordering, or in same order as the AffHomUng variable groups if that is set.
        bool is_patched_ = false;   ///< Indicator of whether the system has been patched.

        mutable bool is_differentiated_ = false; ///< orchestrator flag: have the blocks been differentiated + synced since the last structural change.

        std::vector<Block> blocks_; ///< Evaluation blocks.  Every System has one (a PolynomialBlock for its functions); structured systems (MHom, linear forms) add more.

        std::vector< VariableGroupType > time_order_of_variable_groups_;

        mutable std::tuple< Vec<complex_dbl>, Vec<complex_mp>, Vec<complex_iv_mp>, Vec<complex_iv_dbl> > current_variable_values_;
        mutable std::tuple< complex_dbl, complex_mp, complex_iv_mp, complex_iv_dbl > current_path_value_{}; ///< per-thread path value (node-free; read by CurrentPathValue, written by SetPathVariable)

        mutable VariableGroup variable_ordering_; ///< The assembled ordering of the variables in the system.
        mutable bool have_ordering_ = false;








        friend class boost::serialization::access;
        friend class ParameterHomotopy;   // it builds a homotopy from a family's blocks, and sets its ends

        /*definition of serialize function*/
        template<class Archive>
        void serialize(Archive & ar, const unsigned int /*version*/){
            ar & ungrouped_variables_;
            ar & variable_groups_;
            ar & hom_variable_groups_;

            ar & homogenizing_variables_;

            ar & auxiliary_variable_groups_;
            ar & auxiliary_coordinates_;

            ar & have_path_variable_;
            ar & path_variable_;

            ar & parameters_;
            ar & parameter_values_;
            ar & parameter_has_value_;
            ar & num_parameters_without_a_value_;

            ar & patch_;
            ar & is_patched_;

            // The polynomial path (functions / subfunctions / derivatives / SLP / eval+deriv
            // methods) now lives inside the PolynomialBlock, which is archived as part of blocks_.
            ar & blocks_;


            // now for the cached / mutable things
            // precision_ is gone (ADR-0057): a System has no precision of its own, and
            // transient evaluation state is not archived (see current_variable_values_ below)

            ar & is_differentiated_;

            ar & time_order_of_variable_groups_;

            ar & pre_homogenization_functions_;

            // seal flag round-trips; the memoized digest is recomputed on demand after load
            // (guards against archives written under an older encoding version) (ADR-0042)
            ar & is_sealed_;

            // if (Archive::is_loading::value == true){
                // have_ordering_ = false;}
            // else
            // {
                ar & have_ordering_;
                ar & variable_ordering_;
            // }


            // if (Archive::is_loading::value == true){
            //  std::get<Vec<complex_dbl>>(current_variable_values_).resize(NumVariables());
            //  std::get<Vec<complex_mp>>(current_variable_values_).resize(NumVariables());
            // }
            // // next two lines no matter what
            // ar & std::get<Vec<complex_dbl>>(current_variable_values_);
            // ar & std::get<Vec<complex_mp>>(current_variable_values_);

            // A loaded system joins the live node universe (ADR-0068).  An archive builds nodes
            // through their default constructors, never through Make, so what comes out is
            // content-equal to the original and shares none of its nodes: its x is not THE x,
            // and it could not be combined with the system it was copied from.  Every load
            // goes through here -- pickle, copy, deepcopy, the MPI broadcast, the records
            // loader -- so the repair is made here rather than asked of each of them.
            if (Archive::is_loading::value)
            {
                node::ReinternMemo memo;
                ReinternNodes(memo);
            }
        }


    public:
        EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    };


    /**
    \brief Concatenate two compatible systems.

    Two systems are compatible for concatenation if they have the same variable structure, and if they have the same patch (if patched).

    \param sys1 The top system.
    \param sys2 The bottom system.

    If both patched both must have same patch.  If not both are patched, then the patch will propagate to the returned system.

    If the two patches have differing variable orderings, the call to Concatenate will throw.
    */
    System Concatenate(System sys1, System const& sys2);

    /**
    \brief The system with the functions of both: \p top's and then \p bottom's.  Its solutions
    are the common solutions of the two.  \see Concatenate

    \param top The system whose functions come first.
    \param bottom The system whose functions come second.
    \return The concatenated system.
    */
    System operator&(System const& top, System const& bottom);



    /**
    \brief Produce a path-variable name guaranteed not to collide with any variable in `target`.

    Returns `base` if `target` has no variable of that name; otherwise appends `_1`, `_2`, ...
    to `base` and returns the first candidate absent from the system's VariableNameSet.  The
    result is deterministic (depends only on `target`'s variable names and `base`), so a caller
    that must recompute it later -- e.g. to decide whether a homotopy needs rebuilding -- gets the
    same answer.  Used by the auto-construct homotopy path so a user variable named `t` (or even
    the zero-dim sentinel name) can never clash with the injected path variable.

    \param target The system whose variable names must be avoided.
    \param base The desired path-variable name (mangled only if it collides).
    \return A name not present in `target.VariableNameSet()`.
    */
    std::string UniquePathVariableName(System const& target, std::string base = "t");

    /**
    \brief Form the straight-line homotopy H = (1-t)*target + gamma*t*start, in which every row deforms.

    The path variable `t` is added to the returned homotopy, tracked from t=1 (where H is gamma*start, so its roots are start's solutions) down to t=0 (where H is
    target).  When either system carries a structured evaluation block (e.g. a products-of-linears
    start system) it cannot be fused by node arithmetic, so the two systems are combined with a
    BlendBlock that evaluates whole Systems; otherwise the node-arithmetic combination is used.
    This is the construction the zero-dim solver uses for its own start systems.

    To hold some rows as they are and deform only the others, give the held rows as `fixed`: see
    the other overload.  To move between two members of one family, where only parameter values
    change, see MakeParameterHomotopyProjectivized and MakeParameterHomotopyAsGiven.

    The path variable is named `t`, or `t_1`, `t_2`, ... when a variable of the target or the start
    has that name (UniquePathVariableName).  To name it, see the overload that takes a name.

    \param target The target system (H at t=0).
    \param start The start system whose solutions seed the homotopy (H at t=1).
    \param gamma Which gamma: `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.  There is
           no default.  A random one is drawn here, of modulus one, at the maximum precision.
    */
    System MakeStraightLineHomotopy(System const& target, System const& start, Gamma const& gamma);

    /**
    \brief Form the straight-line homotopy H = (1-t)*target + gamma*t*start, with a path variable of
    the name given.

    As the overload that chooses the name, in every other way.

    \param target The target system (H at t=0).
    \param start The start system whose solutions seed the homotopy (H at t=1).
    \param gamma Which gamma: `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.
    \param path_variable_name The name of the homotopy's path variable, used as it is.
    \throws InvalidArgument if the name is empty, or a variable of the systems has it.
    */
    System MakeStraightLineHomotopy(System const& target, System const& start, Gamma const& gamma,
                                    std::string const& path_variable_name);

    /**
    \brief Throw unless two systems describe points the same way, so that combining them is meaningful.

    Checks that the two are over THE SAME VARIABLES: the same variable objects, in the same
    groups, in the same order -- and, when both are patched, that they carry the same patch.
    An unpatched system is free to adopt the other's, which is what `System+=System` does.
    Variables are canonical by name, so "the same object" and "the same name" are one
    statement, and a system that came out of an archive satisfies it (ADR-0068).

    It compares the variables, not how many there are.  Two systems over `(x, y)` and
    `(y, x)` agree in every count and mean different things by a point; a blend of them
    evaluates one of them with its coordinates exchanged, and nothing downstream notices.
    The same goes for combining a projective system with an affine one, or two projective
    systems on different patches.  This is the check that notices, and every operation that
    combines systems makes it: `Concatenate`, `MakeStraightLineHomotopy`, `+=`.

    A system that declares no variables at all is not checked by those operations: it takes
    the other's variable structure (see AdoptVariableStructure).

    \param a The first system.
    \param b The second system.
    \param operation The name of the operation being attempted, for the message.
    \param a_name How to refer to `a` in the message, e.g. "the target system".
    \param b_name How to refer to `b` in the message.
    \throws std::runtime_error If the two cannot meaningfully be combined.
    */
    void CheckVariableStructuresMatch(System const& a, System const& b,
                                      std::string const& operation,
                                      std::string const& a_name, std::string const& b_name);

    /**
    \brief Give a system that declares no variables the variable structure of another.

    The groups, their order, and the homogenizing variables are taken from `from`.  A path
    variable `into` already has is kept.  This is what the combining operations do with an
    operand that says nothing about variables: it is taken to be over the other operand's.

    \param into The system to receive the structure; it must declare no variables.
    \param from The system whose variable structure is taken.
    \throws std::runtime_error If `into` already declares variables.
    */
    void AdoptVariableStructure(System& into, System const& from);

    /**
    \brief Form the straight-line homotopy that holds the rows of `fixed` and deforms only the others.

    `fixed` holds the equations that do not change (a polynomial system, linear rows that stay);
    `start` and `target` hold just the rows that deform, agreeing in function count and variable
    structure.  The result is

        H = [ fixed's blocks (unchanged) ;  (1-t)*target + gamma*t*start ]

    with the deforming rows produced by a single `BlendBlock` over `target`/`start` and the fixed
    rows kept as their own sibling blocks.  The fixed blocks are autonomous: they are evaluated
    once per point, carry no gamma, and contribute zero to `dH/dt`.  At t=1 the deforming rows are
    `gamma*start` (so the start points are roots of `fixed` together with `start`), at t=0 they
    are `target`.

    The fixed rows come first, then the deforming rows; the system the endpoints solve is `fixed`
    concatenated with `target`.

    This is the regeneration step, a product of linears deformed into a polynomial while a slice
    is held.  To move a slice, or any parameter, between two values, use a parameter homotopy.

    The path variable is named `t`, or `t_1`, `t_2`, ... when a variable of the three systems has
    that name (UniquePathVariableName).  To name it, see the overload that takes a name.

    \param target The deforming rows at t=0.
    \param start The deforming rows at t=1 (their roots, with `fixed`, are the start points).
    \param fixed The equations that do not change.
    \param gamma Which gamma: `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.  There is
           no default.  A random one is drawn here, of modulus one, at the maximum precision.
    \throws InvalidArgument if a function of `fixed` is also among the deforming rows, or a
            deforming row is the same at both ends.
    */
    System MakeStraightLineHomotopy(System const& target, System const& start, System const& fixed,
                                    Gamma const& gamma);

    /**
    \brief Form the straight-line homotopy that holds the rows of `fixed` and deforms only the
    others, with a path variable of the name given.

    As the overload that chooses the name, in every other way.

    \param target The deforming rows at t=0.
    \param start The deforming rows at t=1.
    \param fixed The equations that do not change.
    \param gamma Which gamma: `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.
    \param path_variable_name The name of the homotopy's path variable, used as it is.
    \throws InvalidArgument if the name is empty or a variable of the systems has it, if a function
            of `fixed` is also among the deforming rows, or if a deforming row is the same at both ends.
    */
    System MakeStraightLineHomotopy(System const& target, System const& start, System const& fixed,
                                    Gamma const& gamma, std::string const& path_variable_name);

    /**
    \brief Do a deep clone of the system.  This includes the entire structure, variables, etc.  everything.
    */
    System Clone(System const& sys);

    /**
    \brief Free form function for simplifying systems.
    */
    void Simplify(System & sys);

    /**
    \brief Hash-cons a System: return the live sealed representative with equal
    ContentDigest() if one exists, else seal and register the candidate (ADR-0042).

    The System-level analogue of node::Intern / InternProgram: a process-global,
    mutex-guarded, weak (self-cleaning) table keyed by the full 256-bit content digest, so
    no equality disambiguation chain is needed.  The candidate is sealed as a side effect
    (an interned identity must not mutate); the returned handle is const -- interned
    Systems are shared.  Copy an interned System to get an unsealed, mutable one.

    \param candidate The system to intern; sealed if it becomes the representative.
    \return The shared representative (the candidate itself on a table miss).
    */
    std::shared_ptr<const System> InternSystem(std::shared_ptr<System> const& candidate);

    /**
    \brief Load a System from a text archive and unify it with the live intern universe
    (ADR-0042): deserialize, ReinternNodes, InternSystem.

    The returned handle is the live sealed representative: if an equal system already
    exists in memory, THAT one comes back (its nodes shared with everything else); the
    loaded copy is discarded.  This is the cross-session identity entry point -- the same
    system loaded from two archives, or loaded and independently rebuilt, is one object.

    \param in The stream holding a boost text archive written by `oa << system`.
    \return The interned representative of the loaded system.
    */
    std::shared_ptr<const System> LoadSystemUnified(std::istream& in);

    /**
    \brief The version token of the System canonical encoding -- the first word of every
    encoding text and the schema of every archived system definition.

    Bump it (and regenerate the golden digest fixture, and APPEND to the version registry, in
    the same commit) whenever the emitted text changes in any way, including the ORDER the
    session canonicalization gives operands: the encoder writes them in that order.
    History: `b2sysenc/1` (ADR-0042); `b2sysenc/2` when the canonicalization tie-break moved
    from the printed form to the canonical encoding (ADR-0059); `b2sysenc/3` when it moved to
    the content key, a Merkle hash of the canonical encoding (ADR-0073).
    */
    inline constexpr char SystemEncodingVersion[] = "b2sysenc/3";

    /// \cond INTERNAL
    // Explicit instantiation declarations for the two concrete numeric types.
    // Definitions live in core/src/system/system.cpp.
    // Suppresses re-instantiation of the heavy Eval/Jacobian/Set template bodies
    // (with their eval_method_ switch trees) in every including TU.

    extern template void System::EvalInPlace<complex_dbl>(Vec<complex_dbl>&) const;
    extern template void System::EvalInPlace<complex_mp>(Vec<complex_mp>&) const;
    extern template void System::EvalInPlace<complex_iv_mp>(Vec<complex_iv_mp>&) const;
    extern template void System::EvalInPlace<complex_iv_dbl>(Vec<complex_iv_dbl>&) const;

    extern template Vec<complex_dbl> System::Eval<complex_dbl>() const;
    extern template Vec<complex_mp> System::Eval<complex_mp>() const;
    extern template Vec<complex_iv_mp> System::Eval<complex_iv_mp>() const;
    extern template Vec<complex_iv_dbl> System::Eval<complex_iv_dbl>() const;

    extern template void System::JacobianInPlace<complex_dbl>(Mat<complex_dbl>&) const;
    extern template void System::JacobianInPlace<complex_mp>(Mat<complex_mp>&) const;
    extern template void System::JacobianInPlace<complex_iv_mp>(Mat<complex_iv_mp>&) const;
    extern template void System::JacobianInPlace<complex_iv_dbl>(Mat<complex_iv_dbl>&) const;

    extern template Mat<complex_dbl> System::Jacobian<complex_dbl>() const;
    extern template Mat<complex_mp> System::Jacobian<complex_mp>() const;
    extern template Mat<complex_iv_mp> System::Jacobian<complex_iv_mp>() const;
    extern template Mat<complex_iv_dbl> System::Jacobian<complex_iv_dbl>() const;

    extern template Mat<complex_dbl> System::Jacobian<complex_dbl>(const Vec<complex_dbl>&) const;
    extern template Mat<complex_mp> System::Jacobian<complex_mp>(const Vec<complex_mp>&) const;
    extern template Mat<complex_iv_mp> System::Jacobian<complex_iv_mp>(const Vec<complex_iv_mp>&) const;
    extern template Mat<complex_iv_dbl> System::Jacobian<complex_iv_dbl>(const Vec<complex_iv_dbl>&) const;

    extern template void System::JacobianInPlace<complex_dbl>(Mat<complex_dbl>&, const Vec<complex_dbl>&) const;
    extern template void System::JacobianInPlace<complex_mp>(Mat<complex_mp>&, const Vec<complex_mp>&) const;
    extern template void System::JacobianInPlace<complex_iv_mp>(Mat<complex_iv_mp>&, const Vec<complex_iv_mp>&) const;
    extern template void System::JacobianInPlace<complex_iv_dbl>(Mat<complex_iv_dbl>&, const Vec<complex_iv_dbl>&) const;

    extern template void System::TimeDerivativeInPlace<complex_dbl>(Vec<complex_dbl>&) const;
    extern template void System::TimeDerivativeInPlace<complex_mp>(Vec<complex_mp>&) const;
    extern template void System::TimeDerivativeInPlace<complex_iv_mp>(Vec<complex_iv_mp>&) const;
    extern template void System::TimeDerivativeInPlace<complex_iv_dbl>(Vec<complex_iv_dbl>&) const;

    extern template Vec<complex_dbl> System::TimeDerivative<complex_dbl>() const;
    extern template Vec<complex_mp> System::TimeDerivative<complex_mp>() const;
    extern template Vec<complex_iv_mp> System::TimeDerivative<complex_iv_mp>() const;
    extern template Vec<complex_iv_dbl> System::TimeDerivative<complex_iv_dbl>() const;

    extern template void System::SetVariables<complex_dbl>(const Vec<complex_dbl>&) const;
    extern template void System::SetVariables<complex_mp>(const Vec<complex_mp>&) const;
    extern template void System::SetVariables<complex_iv_mp>(const Vec<complex_iv_mp>&) const;
    extern template void System::SetVariables<complex_iv_dbl>(const Vec<complex_iv_dbl>&) const;

    extern template void System::SetPathVariable<complex_dbl>(complex_dbl const&) const;
    extern template void System::SetPathVariable<complex_mp>(complex_mp const&) const;
    extern template void System::SetPathVariable<complex_iv_mp>(complex_iv_mp const&) const;
    extern template void System::SetPathVariable<complex_iv_dbl>(complex_iv_dbl const&) const;

    extern template void System::SetAndReset<complex_dbl>(Vec<complex_dbl> const&, complex_dbl const&) const;
    extern template void System::SetAndReset<complex_mp>(Vec<complex_mp> const&, complex_mp const&) const;
    extern template void System::SetAndReset<complex_iv_mp>(Vec<complex_iv_mp> const&, complex_iv_mp const&) const;
    extern template void System::SetAndReset<complex_iv_dbl>(Vec<complex_iv_dbl> const&, complex_iv_dbl const&) const;

    extern template void System::SetAndReset<complex_dbl>(Vec<complex_dbl> const&) const;
    extern template void System::SetAndReset<complex_mp>(Vec<complex_mp> const&) const;
    extern template void System::SetAndReset<complex_iv_mp>(Vec<complex_iv_mp> const&) const;
    extern template void System::SetAndReset<complex_iv_dbl>(Vec<complex_iv_dbl> const&) const;
    /// \endcond

}









#endif // for the ifndef include guards
