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




    /// \brief RAII guard setting the multiprecision variable-precision options for the current thread, restoring on scope exit.
    // shamelessly adapted from the documentation for variable precision in Boost.Multiprecision.
    // see https://www.boost.org/doc/libs/1_82_0/libs/multiprecision/doc/html/boost_multiprecision/tut/variable.html
    struct scoped_mpfr_precision_options_this_thread
    {
       boost::multiprecision::variable_precision_options saved_options;  ///< The options to restore on destruction.

       /// \brief Save the current thread options and set the given ones.
       scoped_mpfr_precision_options_this_thread(boost::multiprecision::variable_precision_options opts) : saved_options(real_mp::thread_default_variable_precision_options())
       {
          real_mp::thread_default_variable_precision_options(opts);
       }

       ~scoped_mpfr_precision_options_this_thread()
       {
          real_mp::thread_default_variable_precision_options(saved_options);
       }

       /// \brief Set the thread options again (without changing what will be restored).
       void reset(boost::multiprecision::variable_precision_options opts)
       {
          real_mp::thread_default_variable_precision_options(opts);
       }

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
    struct scoped_uniform_precision_this_thread
    {
       unsigned saved_real_precision;     ///< real_mp's thread precision (digits), restored on destruction.
       unsigned saved_complex_precision;  ///< complex_mp's thread precision (digits), restored on destruction.
       boost::multiprecision::variable_precision_options saved_real_options;     ///< real_mp's thread policy, restored on destruction.
       boost::multiprecision::variable_precision_options saved_complex_options;  ///< complex_mp's thread policy, restored on destruction.

       /// \brief Save the thread's precisions and policies, and set the given precision and assume_uniform_precision.
       /// \param digits The precision every operand has, in decimal digits.
       explicit scoped_uniform_precision_this_thread(unsigned digits) :
            saved_real_precision(real_mp::thread_default_precision()),
            saved_complex_precision(complex_mp::thread_default_precision()),
            saved_real_options(real_mp::thread_default_variable_precision_options()),
            saved_complex_options(complex_mp::thread_default_variable_precision_options())
       {
          real_mp::thread_default_precision(digits);
          complex_mp::thread_default_precision(digits);
          real_mp::thread_default_variable_precision_options(bmp::variable_precision_options::assume_uniform_precision);
          complex_mp::thread_default_variable_precision_options(bmp::variable_precision_options::assume_uniform_precision);
       }

       ~scoped_uniform_precision_this_thread()
       {
          real_mp::thread_default_variable_precision_options(saved_real_options);
          complex_mp::thread_default_variable_precision_options(saved_complex_options);
          real_mp::thread_default_precision(saved_real_precision);
          complex_mp::thread_default_precision(saved_complex_precision);
       }

       scoped_uniform_precision_this_thread(scoped_uniform_precision_this_thread const&) = delete;
       scoped_uniform_precision_this_thread& operator=(scoped_uniform_precision_this_thread const&) = delete;
    };



    /// \brief RAII guard setting the multiprecision variable-precision options for all threads, restoring on scope exit.
    struct scoped_mpfr_precision_options_all_threads
    {
       boost::multiprecision::variable_precision_options saved_options_all_threads;  ///< The all-thread options to restore.
       boost::multiprecision::variable_precision_options saved_options_this_thread;  ///< The current-thread options to restore.

       /// \brief Save the current global and thread options and set the given ones for both.
       scoped_mpfr_precision_options_all_threads(boost::multiprecision::variable_precision_options opts) :
            saved_options_all_threads(real_mp::default_variable_precision_options()),
            saved_options_this_thread(real_mp::thread_default_variable_precision_options())
       {
          real_mp::default_variable_precision_options(opts);
          real_mp::thread_default_variable_precision_options(opts);
       }

       ~scoped_mpfr_precision_options_all_threads()
       {
          real_mp::default_variable_precision_options(saved_options_all_threads);
          real_mp::thread_default_variable_precision_options(saved_options_this_thread);
       }

       /// \brief Set both the global and thread options again (without changing what will be restored).
       void reset(boost::multiprecision::variable_precision_options opts)
       {
          real_mp::default_variable_precision_options(opts);
          real_mp::thread_default_variable_precision_options(opts);
       }

    };






    /// \brief Get the global default precision (digits) for multiprecision numbers.
    inline auto DefaultPrecision()
    {
        auto p = real_mp::default_precision();
        assert(p==complex_mp::default_precision() && "precision of real and complex multiprecision numbers have drifted...");
        return p;
    }

    /// \brief Set the global default precision (digits) for multiprecision numbers, on this thread and globally.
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

    // Sets thread-local precision only — does NOT write the global default_precision.
    // Safe to call concurrently from multiple std::thread workers tracking at different
    // precisions. Use instead of DefaultPrecision() inside per-thread tracking loops.
    /// \brief Set the precision (digits) for the current thread only (does not touch the global default).
    inline void SetThreadPrecision(unsigned prec)
    {
        real_mp::thread_default_precision(prec);
        complex_mp::thread_default_precision(prec);
    }

    /// \brief Get the current thread's precision (digits).
    inline unsigned ThreadPrecision()
    {
        return static_cast<unsigned>(real_mp::thread_default_precision());
    }

    /**
    \brief RAII guard: work at a precision on this thread, and put back the precision the thread had.

    For anything that computes at a precision of its own choosing (an evaluation at the precision of
    the point it is handed, an algorithm at the precision of its inputs) and must leave the caller's
    precision as it found it.  Only the thread's precision is touched, never the process-wide default.

    A thread that had no precision yet (0: a thread that has made no multiprecision number, on a
    Boost where the thread default does not start from the global one) is left at the working
    precision: 0 is a state in which default construction aborts, and is not worth restoring.
    */
    struct scoped_thread_precision
    {
        unsigned saved;  ///< The thread's precision on entry, restored on scope exit.

        /// \brief Save the thread's precision and set it to \p digits.
        /// \param digits the precision to work at, in digits.
        explicit scoped_thread_precision(unsigned digits) : saved(ThreadPrecision())
        {
            if (saved != digits)
                SetThreadPrecision(digits);
        }

        ~scoped_thread_precision()
        {
            if (saved != 0 && ThreadPrecision() != saved)
                SetThreadPrecision(saved);
        }

        scoped_thread_precision(scoped_thread_precision const&) = delete;
        scoped_thread_precision& operator=(scoped_thread_precision const&) = delete;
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

    /// \brief Query whether either component of a multiprecision complex number is NaN.
    inline
    bool isnan(complex_mp const& num){return isnan(num.real()) || isnan(num.imag());};



    using std::polar;
} // re: namespace bertini











#endif
