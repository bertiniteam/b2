//This file is part of Bertini 2.
//
//mpfr_complex.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//mpfr_complex.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with mpfr_complex.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file mpfr_complex.hpp

\brief The main multiprecision complex number type.  This is essentially boost::multiprecision' complex
*/


#ifndef BERTINI_MPFR_COMPLEX_HPP
#define BERTINI_MPFR_COMPLEX_HPP





#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/serialization/split_member.hpp>

#include <string>
#include <exception>
#include <assert.h>



#include "bertini2/mpfr_extensions.hpp"




#include <boost/multiprecision/mpc.hpp>

namespace bertini{

namespace bmp = boost::multiprecision;
using bmp::backends::mpc_complex_backend;

#ifdef BMP_EXPRESSION_TEMPLATES
    using complex_mp = bmp::number<mpc_complex_backend<0>, bmp::et_on >;  ///< The arbitrary-precision complex number type.
#else
    using complex_mp = bmp::number<mpc_complex_backend<0>, bmp::et_off >;  ///< The arbitrary-precision complex number type.
#endif

    /// \brief The default Boost.Multiprecision variable-precision policy used by bertini.
    inline auto DefaultPrecisionPolicy(){
        return bmp::variable_precision_options::preserve_related_precision;
    }




    /// \brief Get the global default precision (digits): what a multiprecision number made on a thread
    /// that has set no precision of its own gets.
    inline unsigned DefaultPrecision()
    {
        auto p = real_mp::default_precision();
        assert(p==complex_mp::default_precision() && "precision of real and complex multiprecision numbers have drifted...");
        return static_cast<unsigned>(p);
    }

    /**
    \brief Set the default precision (digits) for multiprecision numbers made from now on: the global
    default, and this thread's.

    Both, because what this thread makes follows its own precision, not the global one: setting only
    the global default would change nothing here, and other threads, the thread pool's workers among
    them, start from the global one.  To change only this thread's, use ThreadPrecision(unsigned).
    */
    inline void DefaultPrecision(unsigned prec)
    {
        real_mp::default_precision(prec);
        complex_mp::default_precision(prec);
        // Boost.Multiprecision >= 1.87 reads thread_default_precision when
        // default-constructing mpfr temporaries (including those created by
        // boost::python const& extractors). If left at 0, mpfr_init2 aborts.
        // Set both so that calls to default_precision() align thread-local
        // with the static default. See commit 3111255b for original context.
        real_mp::thread_default_precision(prec);
        complex_mp::thread_default_precision(prec);
#ifdef BMP_EXPRESSION_TEMPLATES
        // With ET on, the default global policy for mpc_complex_backend is preserve_related_precision
        // and for mpfr_float_backend it is preserve_target_precision. Both differ from what we want.
        // Setting preserve_related_precision per-thread mirrors the mpc_complex_backend global default
        // and ensures copy/construction semantics match the et_off behavior. Specifically:
        //   - mpc_complex copy ctor uses preserve_related_precision() (>= 3) to preserve source precision
        //   - assign_components_set_precision uses preserve_component_precision() (>= 2) to resize
        //     a complex from real components at higher-than-default precision
        //   - mpc_complex = real_mp uses preserve_component_precision() (>= 2) to resize
        // preserve_related_precision satisfies all three thresholds.
        // For real_mp, preserve_related_precision also enables source-precision-preserving copies.
        real_mp::thread_default_variable_precision_options(
            bmp::variable_precision_options::preserve_related_precision);
        complex_mp::thread_default_variable_precision_options(
            bmp::variable_precision_options::preserve_related_precision);
#endif
    }

    /// \brief Get this thread's precision (digits): what a multiprecision number made on this thread gets.
    inline unsigned ThreadPrecision()
    {
        auto p = real_mp::thread_default_precision();
        assert(p==complex_mp::thread_default_precision() && "thread precision of real and complex multiprecision numbers have drifted...");
        return static_cast<unsigned>(p);
    }

    /**
    \brief Set this thread's precision (digits), leaving the global default alone.

    Safe to call concurrently from several threads working at different precisions: use it, not
    DefaultPrecision(unsigned), in per-thread work.
    */
    inline void ThreadPrecision(unsigned prec)
    {
        real_mp::thread_default_precision(prec);
        complex_mp::thread_default_precision(prec);
    }

    /**
    \brief RAII guard for this thread's precision: on leaving the scope, however it is left, the thread
    has the precision it had on entering.

    Two uses.  Constructed with a precision, it works at that precision for the scope, and the scope
    is expected to leave it there: a debug build checks on exit that nothing inside changed the
    thread's precision without putting it back.  Constructed with none, it only restores, and the
    scope may change the thread's precision as often as it likes (an algorithm that escalates).

    A guard governs the numbers made inside it, not the numbers that exist: each keeps its own
    precision.  And it governs this thread only.

    A thread that had no precision yet (0: a thread that has made no multiprecision number, on a
    Boost where the thread default does not start from the global one) is left at the working
    precision: 0 is a state in which default construction aborts, and is not worth restoring.

    Name the guard (`ScopedThreadPrecision at_fifty(50);`): an unnamed one is destroyed at once.
    */
    class ScopedThreadPrecision
    {
    public:
        /// \brief Save this thread's precision, to be restored on scope exit; the scope may change it freely.
        ScopedThreadPrecision() : saved_(ThreadPrecision()), working_(0), exceptions_(std::uncaught_exceptions()) {}

        /// \brief Save this thread's precision and set it to \p digits for the scope.
        /// \param digits the precision to work at, in digits.
        explicit ScopedThreadPrecision(unsigned digits) : saved_(ThreadPrecision()), working_(digits), exceptions_(std::uncaught_exceptions())
        {
            if (saved_ != digits)
                ThreadPrecision(digits);
        }

        ~ScopedThreadPrecision()
        {
            // not checked while an exception leaves the scope: whatever was mid-way is abandoned
            assert((working_ == 0 || std::uncaught_exceptions() > exceptions_ || ThreadPrecision() == working_)
                && "the thread's precision was changed inside a ScopedThreadPrecision and not put back");
            if (saved_ != 0 && ThreadPrecision() != saved_)
                ThreadPrecision(saved_);
        }

        ScopedThreadPrecision(ScopedThreadPrecision const&) = delete;
        ScopedThreadPrecision& operator=(ScopedThreadPrecision const&) = delete;

    private:
        unsigned saved_;    ///< The thread's precision on entry, restored on scope exit.
        unsigned working_;  ///< The precision the scope works at; 0 for a guard that only restores.
        int exceptions_;    ///< Exceptions in flight on entry: more on exit means the scope is being unwound.
    };

    /**
    \brief RAII guard for the default precision, global and this thread's, as DefaultPrecision(unsigned)
    sets them: on leaving the scope, however it is left, both are as they were on entering.

    The two uses of ScopedThreadPrecision: with a precision, work at it and (in a debug build) check
    on exit that the scope left it there; with none, only restore.  Unlike a ScopedThreadPrecision,
    this reaches threads started inside the scope, which take the global default.

    Name the guard (`ScopedDefaultPrecision at_fifty(50);`): an unnamed one is destroyed at once.
    */
    class ScopedDefaultPrecision
    {
    public:
        /// \brief Save the default precisions, to be restored on scope exit; the scope may change them freely.
        ScopedDefaultPrecision() : saved_default_(DefaultPrecision()), saved_thread_(ThreadPrecision()), working_(0), exceptions_(std::uncaught_exceptions()) {}

        /// \brief Save the default precisions and set both to \p digits for the scope.
        /// \param digits the precision to work at, in digits.
        explicit ScopedDefaultPrecision(unsigned digits) : saved_default_(DefaultPrecision()), saved_thread_(ThreadPrecision()), working_(digits), exceptions_(std::uncaught_exceptions())
        {
            DefaultPrecision(digits);
        }

        ~ScopedDefaultPrecision()
        {
            // not checked while an exception leaves the scope: whatever was mid-way is abandoned
            assert((working_ == 0 || std::uncaught_exceptions() > exceptions_ || (DefaultPrecision() == working_ && ThreadPrecision() == working_))
                && "the default precision was changed inside a ScopedDefaultPrecision and not put back");
            real_mp::default_precision(saved_default_);
            complex_mp::default_precision(saved_default_);
            if (saved_thread_ != 0)
                ThreadPrecision(saved_thread_);
        }

        ScopedDefaultPrecision(ScopedDefaultPrecision const&) = delete;
        ScopedDefaultPrecision& operator=(ScopedDefaultPrecision const&) = delete;

    private:
        unsigned saved_default_;  ///< The global default on entry, restored on scope exit.
        unsigned saved_thread_;   ///< This thread's precision on entry, restored on scope exit.
        unsigned working_;        ///< The precision the scope works at; 0 for a guard that only restores.
        int exceptions_;          ///< Exceptions in flight on entry: more on exit means the scope is being unwound.
    };

    /**
    \brief RAII guard setting Boost's variable-precision policy for real_mp and complex_mp on this
    thread, and restoring it on scope exit.
    */
    // shamelessly adapted from the documentation for variable precision in Boost.Multiprecision.
    // see https://www.boost.org/doc/libs/1_82_0/libs/multiprecision/doc/html/boost_multiprecision/tut/variable.html
    class ScopedThreadPrecisionOptions
    {
    public:
        /// \brief Save this thread's policies and set \p opts for both number types.
        /// \param opts the policy for the scope.
        explicit ScopedThreadPrecisionOptions(bmp::variable_precision_options opts) :
            saved_real_(real_mp::thread_default_variable_precision_options()),
            saved_complex_(complex_mp::thread_default_variable_precision_options())
        {
            real_mp::thread_default_variable_precision_options(opts);
            complex_mp::thread_default_variable_precision_options(opts);
        }

        ~ScopedThreadPrecisionOptions()
        {
            real_mp::thread_default_variable_precision_options(saved_real_);
            complex_mp::thread_default_variable_precision_options(saved_complex_);
        }

        ScopedThreadPrecisionOptions(ScopedThreadPrecisionOptions const&) = delete;
        ScopedThreadPrecisionOptions& operator=(ScopedThreadPrecisionOptions const&) = delete;

    private:
        bmp::variable_precision_options saved_real_;     ///< real_mp's thread policy on entry.
        bmp::variable_precision_options saved_complex_;  ///< complex_mp's thread policy on entry.
    };

    /**
    \brief RAII guard setting Boost's variable-precision policy for real_mp and complex_mp globally and
    on this thread, and restoring both on scope exit.
    */
    class ScopedPrecisionOptions
    {
    public:
        /// \brief Save the global and this thread's policies and set \p opts for all of them.
        /// \param opts the policy for the scope.
        explicit ScopedPrecisionOptions(bmp::variable_precision_options opts) :
            saved_real_(real_mp::default_variable_precision_options()),
            saved_complex_(complex_mp::default_variable_precision_options()),
            this_thread_(opts)
        {
            real_mp::default_variable_precision_options(opts);
            complex_mp::default_variable_precision_options(opts);
        }

        ~ScopedPrecisionOptions()
        {
            real_mp::default_variable_precision_options(saved_real_);
            complex_mp::default_variable_precision_options(saved_complex_);
        }

        ScopedPrecisionOptions(ScopedPrecisionOptions const&) = delete;
        ScopedPrecisionOptions& operator=(ScopedPrecisionOptions const&) = delete;

    private:
        bmp::variable_precision_options saved_real_;     ///< real_mp's global policy on entry.
        bmp::variable_precision_options saved_complex_;  ///< complex_mp's global policy on entry.
        ScopedThreadPrecisionOptions this_thread_;       ///< This thread's policies, set and restored with the global ones.
    };

    /// \brief RAII guard for arithmetic whose operands all have one precision.  For real_mp and
    /// complex_mp on the current thread it sets the precision to that one and Boost's
    /// variable-precision policy to assume_uniform_precision, and restores both on scope exit.
    ///
    /// Under that policy Boost does not read the precision of every operand of every operation
    /// (under b2's usual preserve_related_precision it does, and in an LU factorization those reads
    /// cost about 15% of the time); each result is made at the thread precision.  So use it only
    /// where every operand has the given precision: there, the results are the same as under
    /// preserve_related_precision.
    class ScopedUniformThreadPrecision
    {
    public:
        /// \brief Save the thread's precision and policies, and set the given precision and assume_uniform_precision.
        /// \param digits The precision every operand has, in decimal digits.
        explicit ScopedUniformThreadPrecision(unsigned digits) :
            precision_(digits),
            options_(bmp::variable_precision_options::assume_uniform_precision)
        {}

        ScopedUniformThreadPrecision(ScopedUniformThreadPrecision const&) = delete;
        ScopedUniformThreadPrecision& operator=(ScopedUniformThreadPrecision const&) = delete;

    private:
        // destroyed in reverse: the policy is restored first, then the precision
        ScopedThreadPrecision precision_;          ///< The thread's precision, set and restored.
        ScopedThreadPrecisionOptions options_;     ///< The thread's policies, set and restored.
    };

}


namespace boost { namespace serialization {
    /**
     Save a mpc_complex type to a boost archive.
     */
    template <typename Archive>
    void save(Archive& ar, ::boost::multiprecision::backends::mpc_complex_backend<0> const& r, unsigned /*version*/)
    {
        unsigned num_digits(r.precision());
        ar & num_digits;
        std::string tmp = r.str(0,std::ios::scientific);
        ar & tmp;
    }

    /**
     Load a mpc_complex type from a boost archive.
     */
    template <typename Archive>
    void load(Archive& ar, ::boost::multiprecision::backends::mpc_complex_backend<0>& r, unsigned /*version*/)
    {
        unsigned num_digits;
        ar & num_digits;
        r.precision(num_digits);
        std::string tmp;
        ar & tmp;
        r = tmp.c_str();
    }

}} // re: namespace boost::serialization


/// \cond MPC_SERIALIZATION
BOOST_SERIALIZATION_SPLIT_FREE(::boost::multiprecision::backends::mpc_complex_backend<0>);
/// \endcond






namespace bertini{

    /**
    \brief Get the precision of a number.

    For mpfr_floats, this calls the precision member method for real_mp.
    */
    inline
    auto Precision(complex_mp const& num)
    {
        return num.precision();
    }


    /**
    \brief Change the precision of a number.

    For mpfr_floats, this calls the precision member method for real_mp.
    */
    inline void Precision(complex_mp & num, unsigned prec)
    {
        // Boost rounds both parts to the new precision even when it is already theirs: a rounding
        // that changes nothing, and in a loop over a matrix a cost.  Compare in bits, not digits
        // (two precisions in bits can have the same number of digits).  mpc_get_prec is 0 when the
        // parts' precisions differ, and then both parts are rounded.
        if (mpc_get_prec(num.backend().data()) != static_cast<mpfr_prec_t>(bmp::detail::digits10_2_2(prec)))
            num.precision(prec);
    }

    /// \brief A copy of a complex number at a precision, rounded once from the original; the original is unchanged.
    /// \param num the number to copy
    /// \param prec the copy's precision, in digits
    inline complex_mp AtPrecision(complex_mp const& num, unsigned prec)
    {
        return complex_mp(num, prec);
    }

    /// \brief Query whether either component of a multiprecision complex number is NaN.
    inline
    bool isnan(complex_mp const& num){return isnan(num.real()) || isnan(num.imag());};



    using std::polar;
} // re: namespace bertini











#endif
