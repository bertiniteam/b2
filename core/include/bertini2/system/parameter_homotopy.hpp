//This file is part of Bertini 2.
//
//parameter_homotopy.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_homotopy.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_homotopy.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/parameter_homotopy.hpp

\brief Provides bertini::ParameterHomotopy, the homotopy between two members of a family, and
the two functions that make one.
*/

#pragma once

#include <ostream>
#include <utility>
#include <vector>

#include "bertini2/system/system.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/system/gamma.hpp"
#include "bertini2/system/parameter_values.hpp"
#include "bertini2/system/slice_valued_parameter.hpp"

namespace bertini {

/// \brief The version line of the canonical text of a parameter homotopy with no values
/// (ParameterHomotopy::ParameterizedHomotopyEncodingText).
inline constexpr char ParameterHomotopyEncodingVersion[] = "b2phenc/1";

/**
\brief What moves along a parameter homotopy, between a start and a target: the parameter symbols
whose value changes, and for each slice the linear forms that change.

Everything else is held.  It is decided by comparing the values as they were given, exactly.
*/
struct MovingParameters
{
    VariableGroup symbols;  ///< The parameter symbols whose start and target values differ.
    std::vector<std::pair<SliceValuedParameter, std::vector<unsigned>>> rows_of_slices;  ///< Each slice with a form that differs, and which of its forms do.

    /// \brief Whether nothing moves.
    /// \return Whether there is no symbol and no row.
    bool IsEmpty() const { return symbols.empty() && rows_of_slices.empty(); }
};

/// \brief Print what moves, as `moving: s; rows 1 of the slice 'L'`.
/// \param out The stream.
/// \param moving What moves.
/// \return The stream.
std::ostream& operator<<(std::ostream& out, MovingParameters const& moving);

/**
\brief The homotopy between two members of a family: the family's system, with a path variable,
in which every parameter runs from a start value at t = 1 to a target value at t = 0.

It is built once for a family and a choice of gamma.  Each use then gives it a start and a target:

\code
auto homotopy = MakeParameterHomotopyAsGiven(sliced, Gamma::None());
auto L = sliced.SliceNamed("L");
homotopy.SetStartAndTarget(ParameterValues{{L, witness_slice}}, ParameterValues{{L, another_slice}});
tracker.Setup(..., homotopy.AsSystem());
\endcode

**The start and the target.**  The start gives every parameter of the family a value: each symbol, and each slice
whole.  The target names what moves; a parameter it does not name, and one it names with the
value it has at the start, is held.  A linear form of a slice is named with `L.Rows({k})`.  If
nothing moves, SetStartAndTarget refuses.

**What a parameter does along the path.**  A symbol `s` is `tau*s0 + (1-tau)*s1`, where `tau` is
`t` with no gamma, and with one is `tau(t) = gamma*t / (gamma*t + (1-t))`: equation (6.4), page
104, of Bates, Hauenstein, Sommese and Wampler, "Numerically Solving Polynomial Systems with
Bertini" (SIAM, 2013) \cite bertinibook, where the denominator is written `1 + (gamma-1)*t`.  The
gamma has to be inside, on the symbol's path: `gamma*s0` is another member of
the family, which the start points do not solve.  It is the start member at `t = 1` and the
target member at `t = 0` exactly.  A linear form of a slice that moves is
`gamma*t*(the form at the start) + (1-t)*(the form at the target)`, with `gamma` left out when
there is none: a factor on a linear form does not change where it is zero, so there the gamma
is outside and nothing is divided.  A linear form that is the same at both ends is evaluated as
itself.

**Gamma.**  `Gamma::None()` and a stated gamma are part of the homotopy as it is built.  A random
gamma is a value, like the start and target: it is given with SetGamma by whoever draws it, a solver from
its seed, and until then the homotopy cannot be evaluated.

The tracker is given `AsSystem()`, a System like any other.  A copy of a ParameterHomotopy shares
the compiled program and has its own values, so a solver gives each thread a copy and sets the
start and target on it.
*/
class ParameterHomotopy
{
public:
    /// \brief The family the homotopy is of, as it was given.
    /// \return The system.
    System const& Family() const { return family_; }

    /// \brief The gamma the homotopy was built with.
    /// \return The choice.
    Gamma const& ChosenGamma() const { return gamma_; }

    /// \brief The family as the homotopy was built from it: projectivized (homogenized and
    /// patched, with the homotopy's patch), or as given.  Its parameters have no values.
    /// \return The system.
    System const& PreparedFamily() const { return prepared_; }

    /// \brief Whether the homotopy is over projective coordinates that the family was not given in.
    /// \return Whether it was made by MakeParameterHomotopyProjectivized from an affine family.
    bool IsProjectivized() const { return is_projectivized_; }

    /**
    \brief Give the homotopy its start and target.

    \param start A value for every parameter of the family: each symbol, and each slice whole.
    \param target The values that differ at the end of the path.  What it does not name is held.
    \throws InvalidArgument if the start leaves a parameter out, if either names something that is
            not a parameter of the family, if a slice has another shape or other variables, or
            if nothing moves.
    */
    void SetStartAndTarget(ParameterValues const& start, ParameterValues const& target);

    /**
    \brief Give a homotopy built with a random gamma the gamma that was drawn for it.

    \param gamma The number.
    \throws InvalidOperation unless the homotopy was built with `Gamma::Random()`.
    \throws InvalidArgument if the number is zero, or is a negative real number while the family
            has parameter symbols, whose path would pass through infinity.
    */
    void SetGamma(ExactNumber const& gamma);

    /// \brief A copy of the homotopy with these a start and a target.  \see SetStartAndTarget
    /// \param start A value for every parameter of the family.
    /// \param target The values that differ at the end of the path.
    /// \return The copy.
    ParameterHomotopy Specialize(ParameterValues const& start, ParameterValues const& target) const;

    /// \brief A copy of the homotopy with these a start and a target and this gamma.  \see SetStartAndTarget, SetGamma
    /// \param start A value for every parameter of the family.
    /// \param target The values that differ at the end of the path.
    /// \param gamma The gamma drawn for a homotopy built with `Gamma::Random()`.
    /// \return The copy.
    ParameterHomotopy Specialize(ParameterValues const& start, ParameterValues const& target,
                                 ExactNumber const& gamma) const;

    /// \brief Whether the start and target have been given.
    /// \return Whether SetStartAndTarget was called.
    bool HasStartAndTarget() const { return has_start_and_target_; }

    /// \brief Whether the homotopy can be evaluated: it has its start and target, and its gamma if that is drawn.
    /// \return Whether nothing is missing.
    bool HasEveryValue() const { return has_start_and_target_ && (!gamma_.IsRandom() || has_random_gamma_value_); }

    /// \brief The homotopy as a System with a path variable: what a tracker is given.
    /// \return The system.  It refuses to be evaluated until `HasEveryValue()`.
    System const& AsSystem() const { return homotopy_; }

    /// \brief What moves between the start and target that were given.
    /// \return The symbols, and the rows of each slice.  (The type is named in full because
    /// this function has its name.)
    /// \throws InvalidOperation if the start and target have not been given.
    bertini::MovingParameters const& MovingParameters() const;

    /// \brief Every parameter's value at the start, t = 1, as the start gave it.
    /// \return A value for each symbol and each slice of the family.
    /// \throws InvalidOperation if the start and target have not been given.
    ParameterValues const& StartParameters() const;

    /// \brief Every parameter's value at the target, t = 0: what the target names, and the start's
    /// value for what it does not.
    /// \return A value for each symbol and each slice of the family; each slice whole.
    /// \throws InvalidOperation if the start and target have not been given.
    ParameterValues const& TargetParameters() const;

    /**
    \brief The family as the homotopy was built from it (projectivized, or as given) at its start
    values: the homotopy at t = 1, as a system with no path variable.

    It shares the compiled program and is over the homotopy's coordinates, with the homotopy's
    patch, so a point given in the family's own coordinates is brought onto the homotopy's with
    its HomogenizePoint.

    \return The system.
    \throws InvalidOperation if the start and target have not been given.
    */
    System StartSystem() const;

    /**
    \brief The family as the homotopy was built from it at its target values: the homotopy at
    t = 0, as a system with no path variable, which is the system the paths end on.

    \return The system.
    \throws InvalidOperation if the start and target have not been given.
    */
    System TargetSystem() const;

    /**
    \brief The canonical text of this parameter homotopy with no values: a digest preimage.

    It begins with the line `b2phenc/1` (ParameterHomotopyEncodingVersion), says whether the
    homotopy was projectivized and its kind of gamma (`none`, `random` or `stated`), and then holds
    the System::ParameterizedSystemEncodingText() of the three systems, each after a line with its name and its
    length in bytes: the family as given, the prepared family (with the homotopy's patch, when it
    has one), and the homotopy.  No value is in it: not the start and target, and not gamma's
    value, a stated one included.  What else the object holds (the start and target parameter of
    each symbol, gamma's parameter, which block each slice became) the constructor makes again
    from the prepared family and the kind of gamma.

    \return The text.
    */
    std::string ParameterizedHomotopyEncodingText() const;

    /**
    \brief The identity of this parameter homotopy with no values: the SHA-256 of
    ParameterizedHomotopyEncodingText().

    It is the same for every start, target and gamma's value the homotopy is given, and it is
    what the homotopy's definition is filed under in a records directory.

    \return The digest.
    */
    detail::Digest256 ParameterizedHomotopyDigest() const;

    /**
    \brief Make a parameter homotopy again from the text ParameterizedHomotopyEncodingText() wrote.

    The family and the prepared family are read back (System::FromParameterizedSystemEncoding), and
    the homotopy is built from them as MakeParameterHomotopyAsGiven and
    MakeParameterHomotopyProjectivized build it, with the prepared family's patch, so it is the
    homotopy that wrote the text: the same ParameterizedHomotopyDigest(), and given the same
    start, target and gamma, the same AsSystem().ContentDigest().  Its variables are the ones of
    those names alive in this process, so it combines with the systems it came from.

    \param text The text.
    \param gamma The gamma, of the kind the text says: `Gamma::None()`, `Gamma::Random()`, or for a
           stated gamma `Gamma::Value(g)` with its value, which the text does not hold.
    \return The parameter homotopy, with no start and target.
    \throws ParseError if the text is not one this build writes, or the homotopy built from its
            prepared family is not the one it holds.
    \throws InvalidArgument if the gamma is of another kind than the text says.
    */
    static ParameterHomotopy FromParameterizedHomotopyEncoding(std::string const& text, Gamma const& gamma);

private:
    friend ParameterHomotopy MakeParameterHomotopyProjectivized(System const&, Gamma const&);
    friend ParameterHomotopy MakeParameterHomotopyAsGiven(System const&, Gamma const&);

    /// Build the homotopy of a family that has been prepared: homogenized and patched, or as given.
    ParameterHomotopy(System const& family, System prepared, Gamma const& gamma, bool is_projectivized);

    /// Refuse a gamma the family's parameter symbols cannot take.
    void RequireAGammaTheSymbolsCanTake(ExactNumber const& gamma) const;

    /// Give the gamma's value to everything in the homotopy that reads it.
    void PutGammaInPlace(ExactNumber const& gamma);

    System family_;             ///< the family as given
    System prepared_;           ///< the family as the homotopy was built from it: projectivized, or as given
    System homotopy_;           ///< the homotopy: the prepared family with a path variable and a start and a target for each parameter
    Gamma gamma_ = Gamma::None();  ///< the choice the homotopy was built with
    bool is_projectivized_ = false;
    VariableGroup symbols_;     ///< the family's parameter symbols
    VariableGroup starts_;      ///< for each, the homotopy's parameter that is its value at t = 1
    VariableGroup targets_;     ///< for each, the homotopy's parameter that is its value at t = 0
    std::shared_ptr<node::Variable> gamma_symbol_;  ///< the homotopy's parameter that is gamma; null when no symbol reads one
    std::vector<size_t> moving_blocks_;  ///< for each slice of the family, by place, the index of its moving block in the homotopy
    bool has_start_and_target_ = false;
    bool has_random_gamma_value_ = false;
    bertini::MovingParameters moving_parameters_;  ///< what moves between the start and target given
    ParameterValues start_parameters_;    ///< every parameter's value at the start
    ParameterValues target_parameters_;   ///< every parameter's value at the target

    /// Refuse to say anything about the start and target before they are given.
    void RequireStartAndTarget(std::string const& what) const;
};

/**
\brief The parameter homotopy of a family, over projective coordinates.

The family is homogenized and patched first, on a copy, so that infinity is an ordinary place a
path can reach.  A family that is projective already is taken as it is.

\param family A system with parameters: symbols, slices, or both.  Their values, if they have
       any, play no part.
\param gamma Which gamma: `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.  No default.
\return The homotopy, with no start and target yet.
\throws InvalidArgument if the family has no parameters, has a parameter no function mentions,
        or is a homotopy already; or for a stated gamma that is a negative real number while
        the family has parameter symbols.
\throws UnsuitableSystem if the family cannot be written projectively: it is not polynomial, or
        a block of it cannot be homogenized.  The message says so, and names
        MakeParameterHomotopyAsGiven.
*/
ParameterHomotopy MakeParameterHomotopyProjectivized(System const& family, Gamma const& gamma);

/**
\brief The parameter homotopy of a family, over the coordinates the family is given in.

The choice when the affine coordinates are the point, as in tracking over the reals, and the
only one for a family that is not polynomial.

\param family A system with parameters: symbols, slices, or both.
\param gamma Which gamma: `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.  No default.
\return The homotopy, with no start and target yet.
\throws InvalidArgument if the family has no parameters, has a parameter no function mentions,
        or is a homotopy already; or for a stated gamma that is a negative real number while
        the family has parameter symbols.
*/
ParameterHomotopy MakeParameterHomotopyAsGiven(System const& family, Gamma const& gamma);

} // namespace bertini
