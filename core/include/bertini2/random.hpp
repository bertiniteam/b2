//This file is part of Bertini 2.
//
// bertini2/random.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
// bertini2/random.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with  bertini2/random.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file  bertini2/random.hpp

\brief stuff for generating random numbers
*/

#ifndef BERTINI_RANDOM_HPP
#define BERTINI_RANDOM_HPP




#include "bertini2/mpfr_complex.hpp"
#include "bertini2/records/derive.hpp"
#include <boost/random.hpp>
#include <boost/serialization/split_member.hpp>
#include <boost/serialization/string.hpp>
#include <random>
#include <cstdint>
#include <memory>
#include <string>


namespace bertini
{

    /**
    Set the global RNG seed.  Every value is a seed, 0 included, as in numpy and Python's
    random; SetGlobalSeedFromEntropy asks for an unpredictable one.  Must be called before
    system construction (gamma, patch, TD-constants) to make those setup draws deterministic.

    The classic input format differs: there `randomseed: 0`, its default, means "draw from
    entropy", as in Bertini 1, and the command-line program reads it that way.
    */
    // 0 is a seed here and entropy in the classic format: each follows its users' convention (ADR-0072)
    void SetGlobalSeed(unsigned long seed);

    /**
    Set the global RNG seed to one drawn from std::random_device, and return it, so the run
    can be reproduced by setting that seed.
    */
    unsigned long SetGlobalSeedFromEntropy();

    /**
    Apply a classic input file's `randomseed`, as Bertini 1 does: 0, the default, draws a seed
    from entropy; any other value is the seed.  Only the classic input format reads 0 this way;
    to SetGlobalSeed it is an ordinary seed.

    \param randomseed The value of `randomseed` in the classic input file.
    \return The seed now in effect.
    */
    unsigned long ApplyClassicRandomSeed(unsigned long randomseed);

    /**
    Returns the effective global seed.  If no seed has been set, draws one from entropy on
    the first call and keeps it.
    */
    unsigned long GetGlobalSeed();

    /**
    Reseed this thread's draw stream for a path's track, from the global seed and stream_key.

    This and ReseedThisThreadForTheEndgame are a pair.  A solve calls this before a path's track
    to the endgame boundary, and ReseedThisThreadForTheEndgame before its endgame, both with the
    path's stream key.  The two streams are told apart by a tag, so a path's track and its endgame
    never draw the same numbers, and a path's draws depend on its key and the seed alone, not on
    the thread that runs it or on what ran before it (ADR-0071).

    The solver also draws from the streams of the two largest keys: the gamma and the bounds
    estimate.

    \param stream_key The key of the stream: the path's stream key, for a path.
    */
    void ReseedThisThread(uint64_t stream_key);

    /**
    Reseed this thread's draw stream for a path's endgame, from the global seed and stream_key.

    This and ReseedThisThread are a pair: that one is for a path's track, this one for its endgame.
    The streams this gives are distinct from every stream ReseedThisThread gives, for every key, so
    a path's endgame takes the same stream key as its track.

    \param stream_key The path's stream key, the one its track was given.
    */
    void ReseedThisThreadForTheEndgame(uint64_t stream_key);

    /**
    \brief Reseed this thread's draw stream for the patch of the target a zero-dimensional solve
    builds, from the global seed.

    A ZeroDimSolver builds its target, start system and homotopy when it solves, under the solve's
    seed (ADR-0130), and draws each kind of number from a stream of its own: the patch from this one,
    the start system's coefficients from ReseedThisThreadForTheStartSystem's, and the matrix that
    squares up an over-determined target from ReseedThisThreadForTheRandomization's.  Each stream is
    told apart from every other by a tag, so what one draws does not move what another draws.
    */
    void ReseedThisThreadForThePatch();

    /**
    \brief Reseed this thread's draw stream for the coefficients of the start system a
    zero-dimensional solve builds, from the global seed (see ReseedThisThreadForThePatch).
    */
    void ReseedThisThreadForTheStartSystem();

    /**
    \brief Reseed this thread's draw stream for the matrix that squares up the over-determined
    target of a zero-dimensional solve, from the global seed (see ReseedThisThreadForThePatch).
    */
    void ReseedThisThreadForTheRandomization();

    /**
    Derive a distinct, deterministic child seed for a worker rank from the global (master) seed.
    The MPI manager computes one per worker and hands it over; the worker calls SetGlobalSeed(child),
    giving every process its own non-overlapping deterministic stream -- all reproducible from the one
    user seed, and no two processes ever generate the same random value.
    */
    unsigned long DerivedWorkerSeed(uint64_t worker_index);

    /**
    \brief The seed a solve runs under, from the master seed and what the solve is asked, and from
    nothing else.

    A random stream is named by what it is for (ADR-0130).  A solve's seed names the streams its
    random gamma, its adaptive-precision bounds and its paths draw from, so it is computed from
    what the caller stated and never from the solve's place in the session: a sweep of members
    solved in any order gives each member the same seed, and a script that sets its master seed
    repeats every solve.  The same ask under the same master seed is the same run, however often it
    is asked and however it ended: recalled when recorded, resumed when it did not finish, and
    computed again to the same bits when not recorded.  An independent run is had by setting
    another master seed.  What is asked leaves out the start points and their keys, so a solve and
    a solve from some of its start points share their seed, their gamma and, path by path, their bits.

    The arithmetic is pure integer mixing, the same on every platform, and never a draw from a
    thread's stream, whose position after a threaded solve depends on the scheduling.  The value is
    masked to 32 bits, so it is the same on LP64 and LLP64 platforms, and is never 0, so a recorded
    seed replays through a classic input file, where `randomseed: 0` means "draw from entropy".
    It keeps no state.

    \param digest_of_what_is_asked The digest of what the solve is asked, with no start points,
    keys or seed (`HomotopySolver::WhatIsAsked()`).
    \return A nonzero seed for the solve.
    */
    unsigned long SeedForASolve(std::string const& digest_of_what_is_asked);

    /**
    \brief While one lives, solves run under exactly the seed it was given and derive none.

    It sets the global seed to its seed, so the solver's worker threads, which reseed from
    GetGlobalSeed(), run under it too: it holds for the whole process and not for one thread.  When
    it ends, the calling thread's random state is as it was before it: the master seed, whether one
    was chosen, and the thread's draw stream.

    A solve derives its seed (SeedForASolve) unless one lives.  `retrack` runs a recorded solve
    again under its recorded seed inside one, and Python's `bertini.solve(system, seed=k)` solves
    inside one.  A ZeroDimSolver builds its start system, gamma and patch under the seed of the solve
    it runs (or would run, when an accessor asks before a solve), so inside a scope it builds them
    under the scope's seed.

    Scopes nest in the plain way: an inner scope wins until it ends, and then the outer one holds
    again.  Make and end them on one thread, in the order of a stack.
    */
    class ScopedSolveSeed
    {
    public:
        /// \brief Run solves under \p seed until this ends.
        /// \param seed The seed.
        explicit ScopedSolveSeed(unsigned long seed);

        /// \brief Put back the random state as it was before this was made.
        ~ScopedSolveSeed();

        ScopedSolveSeed(ScopedSolveSeed const&) = delete;             ///< One scope, one place.
        ScopedSolveSeed& operator=(ScopedSolveSeed const&) = delete;  ///< One scope, one place.

    private:
        struct StateBefore;                      ///< What the scope puts back (defined in random.cpp).
        std::unique_ptr<StateBefore> before_;    ///< What the scope puts back.
    };

    /**
    \brief Whether a ScopedSolveSeed lives, so that a solve runs under the global seed as it is and
    derives none.
    \return Whether one lives.
    */
    bool IsAScopedSolveSeedAlive();

    /**
    \brief The random state of a thread: everything its next draws depend on.

    GetRandomState returns the calling thread's, and SetRandomState returns the thread to one, so
    the draws after setting a state are the draws that followed getting it -- a computation
    written out between its stages continues with the numbers an uninterrupted run would have
    drawn (bertiniteam/b2#518).

    Per-path and per-worker streams are not part of it: each is reseeded from the global seed
    and its key when it is used (ReseedThisThread, ReseedThisThreadForTheEndgame, DerivedWorkerSeed).
    */
    struct RandomState
    {
        unsigned long global_seed = 0;      ///< The global seed (GetGlobalSeed).
        bool seed_chosen = false;           ///< Whether a global seed has been chosen yet.
        records::DrawStream draw_stream;    ///< The thread's `b2rand/1` draw stream, the source of every draw.

        /**
        \brief The state as versioned plaintext, lines beginning `b2randstate/1`, which
        FromText reads back.
        */
        std::string ToText() const;

        /**
        \brief The state a ToText text describes.
        \param text The text ToText returned.
        \throws std::invalid_argument if `text` is not such a text, of this version.
        */
        static RandomState FromText(std::string const& text);

        /// \brief Whether the two states make the same draws: every field equal.
        /// \param other The state to compare with.
        bool operator==(RandomState const& other) const;

        /// \brief Whether the two states differ in any field.
        /// \param other The state to compare with.
        bool operator!=(RandomState const& other) const { return !(*this == other); }

        /// Write the state to a Boost.Serialization archive -- for MPI, and beside a system in an
        /// archive -- as its ToText text, so every archive carries the one versioned form and a
        /// load refuses a state of another version.
        template <typename Archive>
        void save(Archive& ar, const unsigned /*version*/) const
        {
            std::string const text = ToText();
            ar & text;
        }

        /// Read a state an archive holds (see save); throws std::invalid_argument as FromText does.
        template <typename Archive>
        void load(Archive& ar, const unsigned /*version*/)
        {
            std::string text;
            ar & text;
            *this = FromText(text);
        }

        BOOST_SERIALIZATION_SPLIT_MEMBER()
    };

    /**
    \brief The calling thread's random state.
    */
    RandomState GetRandomState();

    /**
    \brief Set the calling thread's random state, so its next draws are the ones that followed
    getting `state`.
    \param state A state GetRandomState returned, or RandomState::FromText read.
    */
    void SetRandomState(RandomState const& state);


    /**
    Generate a random integer number between -10^digits and 10^digits
    */
    template <unsigned long digits = 50>
    inline
    mpz_int RandomInt()
    {
        // pinned draw (b2rand/1, ADR-0044): uniform on [-2^(digits/log10(2)), +same]
        return records::ThreadDrawStream().IntSymmetric(mpz_int(1) << digits*1000L/301L);
    }


    /**
    Generate a random rational number with numerator and denomenator between -10^digits and 10^digits
    */
    template <unsigned long digits = 50>
    mpq_rational RandomRat()
    {
        // pinned draws (b2rand/1, ADR-0044).  A zero denominator is redrawn (deterministically):
        // the legacy draw could in principle hand mpq a denominator of 0.
        mpz_int const bound = mpz_int(1) << digits*1000L/301L;
        auto& stream = records::ThreadDrawStream();
        mpz_int const num = stream.IntSymmetric(bound);
        mpz_int den = stream.IntSymmetric(bound);
        while (den == 0)
            den = stream.IntSymmetric(bound);
        return mpq_rational(num, den);
    }


    /**
     Produce a random number with at length_in_digits non-zero digits.

     \tparam length_in_digits The length of the desired random number
     */
    template <unsigned int length_in_digits>
    real_mp RandomMp()
    {
        // Pinned draw (b2rand/1, ADR-0044) from the single per-thread stream shared by
        // every random type, so SetGlobalSeed()/ReseedThisThread() control them all
        // uniformly.  Uniform on [0,1) at length_in_digits digits, bit-identical on
        // every platform.
        real_mp a{records::ThreadDrawStream().UnitRealMp(length_in_digits)};
        return a;
    }

    /**
     a templated function for producing random numbers in the unit interval, of a given number of digits.

     \tparam length_in_digits The length of the desired random number
     \param a the number which will be assigned in this call
     */
    template <unsigned int length_in_digits>
    void RandomMpAssign(real_mp & a)
    {
        a = RandomMp<length_in_digits>();
    }

    /**
     a templated function for producing random numbers in a specified interval, of a given number of digits.

     \tparam length_in_digits The length of the desired random number

     \param left The left bound.
     \param right The right bound.
     */
    template <unsigned int length_in_digits>
    real_mp RandomMp(const real_mp & left, const real_mp & right)
    {
        return (right-left)*RandomMp<length_in_digits>()+left;
    }



    /**
     \brief create a random number, at the current default precision
     */
    real_mp RandomMp();

    /**
     \brief create a random number, at the specified precision

     \param num_digits the precision that you desire.
     */
    real_mp RandomMp(unsigned num_digits);

    /**
     \brief create a random number in a given interval, at the current default precision
    */
    real_mp RandomMp(const real_mp & a, const real_mp & b);

    /**
     \brief create a random number in a given interval, at the specified precision
    */
    real_mp RandomMp(const real_mp & a, const real_mp & b, unsigned num_digits);

    /**
     \brief Set an existing real_mp to a random number, to a given precision.

     This function is how to get random numbers at a precision different from the current default.
     */
    void RandomMpAssign(real_mp & a, unsigned num_digits);




} // re: namespace bertini




namespace bertini{

namespace multiprecision{


using complex = bertini::complex_mp;  ///< Shorthand for the multiprecision complex type within this namespace.
using bertini::RandomMp;



    /**
     Assign to a random real number \f$\in [-1,\,1]\f$, to current default precision.
     */
    inline
    void RandomRealAssign(complex & a, unsigned num_digits)
    {
        const ScopedThreadPrecision at_num_digits(num_digits);
        complex temp(RandomMp(real_mp(-1),real_mp(1),num_digits)); // ,0
        a.swap(temp);
    }

    /**
     Produce a random real number \f$\in [-1,\,1]\f$, to current default precision.
     */
    inline complex RandomReal()
    {
        return complex(RandomMp(real_mp(-1),real_mp(1))); // ,0
    }

    /**
     Produce a random real number \f$\in [-1,\,1]\f$, to specified precision.
     */
    inline complex RandomReal(unsigned num_digits)
    {
        const ScopedThreadPrecision at_num_digits(num_digits);
        auto result = complex(RandomMp(real_mp(-1),real_mp(1),num_digits));// ,0
        return result;
    }







    /**
     Produce a random complex number, to default precision.
     */
    inline complex rand()
    {
        // DRAW ORDER IS A CONTRACT (cross-platform reproducibility, 2026-07-03): the two
        // component draws are sequenced EXPLICITLY -- real first, then imaginary.  Never
        // put two draws in one full-expression: C++ argument evaluation order is
        // unspecified, and gcc really does order them differently on x86_64 vs aarch64
        // (found as an architecture-split seeded-homotopy digest: every (re, im) pair of
        // every seeded coefficient was transposed between the two).
        real_mp const re = RandomMp(real_mp(-1),real_mp(1));
        real_mp const im = RandomMp(real_mp(-1),real_mp(1));
        return complex( re, im );
    }


    /**
     Produce a random unit complex number, to default precision.
     */
    inline complex rand_unit()
    {
        // draw order is a contract: real first, then imaginary (see rand())
        real_mp const re = RandomMp(real_mp(-1),real_mp(1));
        real_mp const im = RandomMp(real_mp(-1),real_mp(1));
        complex returnme( re, im );
        return returnme / abs(returnme);   // normalize to modulus 1 (NOT sqrt(abs), which left modulus sqrt|z|)
    }

    /// \brief Produce a random unit-modulus complex number, to default precision.
    inline complex RandomUnit()
    {
        return rand_unit();
    }


    /**
     Produce a random complex number whose modulus is pulled toward 1, to default precision.

     Draw a box-uniform complex z (real, imag each in [-1,1]) and divide by sqrt(|z|), so the
     result has modulus sqrt(|z|): bounded away from both 0 and infinity, but NOT collapsed onto
     the unit circle (that would be z/abs(z) -- see rand_unit).  This is how Bertini 1 generates
     linear-form coefficients, and it avoids the heavy-tailed scaling of a ratio-of-integers draw
     (RandomRat: numerator/denominator each uniform, so the modulus has fat log-tails).
     */
    inline complex rand_bounded_modulus()
    {
        // draw order is a contract: real first, then imaginary (see rand())
        real_mp re = RandomMp(real_mp(-1),real_mp(1));
        real_mp im = RandomMp(real_mp(-1),real_mp(1));
        complex z( re, im );
        auto m = abs(z);
        while (m == 0)   // measure-zero, but a zero coefficient is degenerate -- redraw
        {
            re = RandomMp(real_mp(-1),real_mp(1));
            im = RandomMp(real_mp(-1),real_mp(1));
            z = complex( re, im );
            m = abs(z);
        }
        return z / sqrt(m);
    }

    /// \brief Produce a random complex number whose modulus is pulled toward 1 (away from 0 and infinity), at default precision.
    inline complex RandomComplexBoundedModulus()
    {
        return rand_bounded_modulus();
    }

    /// \brief Assign to a a random complex number whose modulus is pulled toward 1, at the given precision.
    inline
    void RandomComplexBoundedModulusAssign(complex & a, unsigned num_digits)
    {
        const ScopedThreadPrecision at_num_digits(num_digits);
        a.precision(num_digits);

        // draw order is a contract: real first, then imaginary (see rand())
        real_mp re = RandomMp(real_mp(-1),real_mp(1),num_digits);
        real_mp im = RandomMp(real_mp(-1),real_mp(1),num_digits);
        complex z( re, im );
        auto m = abs(z);
        while (m == 0)
        {
            re = RandomMp(real_mp(-1),real_mp(1),num_digits);
            im = RandomMp(real_mp(-1),real_mp(1),num_digits);
            z = complex( re, im );
            m = abs(z);
        }
        a = std::move(z / sqrt(m));
    }

    /// \brief Produce a random complex number whose modulus is pulled toward 1, at the given precision.
    inline
    complex RandomComplexBoundedModulus(unsigned num_digits)
    {
        complex a;
        RandomComplexBoundedModulusAssign(a, num_digits);
        return a;
    }


    /**
     Produce a random REAL number whose modulus is pulled toward 1, to default precision.

     The real-line analog of rand_bounded_modulus: draw x box-uniform in [-1,1] (imaginary part 0)
     and divide by sqrt(|x|), giving sign(x)*sqrt(|x|) -- bounded away from both 0 and infinity, the
     same Bertini-1 recipe the (complex) start-system and patch coefficients use, but kept REAL so a
     real patch does not complexify a real path.
     */
    inline complex rand_real_bounded_modulus()
    {
        complex z( RandomMp(real_mp(-1),real_mp(1)) );   // imaginary part 0
        auto m = abs(z);
        while (m == 0)   // measure-zero, but a zero coefficient is degenerate -- redraw
        {
            z = complex( RandomMp(real_mp(-1),real_mp(1)) );
            m = abs(z);
        }
        return z / sqrt(m);   // stays real (imag 0 / real = 0)
    }

    /// \brief Produce a random REAL number (imaginary part 0) whose modulus is pulled toward 1, at default precision.
    inline complex RandomRealBoundedModulus()
    {
        return rand_real_bounded_modulus();
    }

    /// \brief Assign to a a random REAL number (imaginary part 0) whose modulus is pulled toward 1, at the given precision.
    inline
    void RandomRealBoundedModulusAssign(complex & a, unsigned num_digits)
    {
        const ScopedThreadPrecision at_num_digits(num_digits);
        a.precision(num_digits);

        complex z( RandomMp(real_mp(-1),real_mp(1),num_digits) );   // imaginary part 0
        auto m = abs(z);
        while (m == 0)
        {
            z = complex( RandomMp(real_mp(-1),real_mp(1),num_digits) );
            m = abs(z);
        }
        a = std::move(z / sqrt(m));   // stays real
    }

    /// \brief Produce a random REAL number (imaginary part 0) whose modulus is pulled toward 1, at the given precision.
    inline
    complex RandomRealBoundedModulus(unsigned num_digits)
    {
        complex a;
        RandomRealBoundedModulusAssign(a, num_digits);
        return a;
    }

    /// \brief Assign a random complex number to a, at the given precision.
    inline
    void rand_assign(complex & a, unsigned num_digits)
    {
        const ScopedThreadPrecision at_num_digits(num_digits);

        // draw order is a contract: real first, then imaginary (see rand())
        real_mp const re = RandomMp(num_digits);
        real_mp const im = RandomMp(num_digits);
        complex_mp temp( re, im );
        a = std::move(temp);
    }

    /// \brief Assign a random complex number to a, at the given precision.
    inline
    void RandomComplexAssign(complex & a, unsigned num_digits)
    {
        rand_assign(a,num_digits);
    }

    /// \brief Produce a random complex number, at the given precision.
    inline
    complex RandomComplex(unsigned num_digits)
    {
        complex z;
        RandomComplexAssign(z, num_digits);
        return z;
    }

    /// \brief Assign a random unit-modulus complex number to a, at the given precision.
    inline
    void RandomUnitAssign(complex & a, unsigned num_digits)
    {
        const ScopedThreadPrecision at_num_digits(num_digits);
        a.precision(num_digits);

        // draw order is a contract: real first, then imaginary (see rand())
        real_mp const re = RandomMp(num_digits);
        real_mp const im = RandomMp(num_digits);
        complex temp(re, im);
        a = std::move(temp/abs(temp));   // normalize to modulus 1 (NOT sqrt(abs))
    }

    /// \brief Produce a random unit-modulus complex number, at the given precision.
    inline
    complex RandomUnit(unsigned num_digits)
    {
        complex a;
        RandomUnitAssign(a,num_digits);
        return a;
    }

}  // namespace multiprecision


} // namespaces
// }



#endif
