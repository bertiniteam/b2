//This file is part of Bertini 2.
//
//system.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//system.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with system.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include <variant>
#include <type_traits>

#include "bertini2/system/system.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/system/slice.hpp"   // for System::LinearFormsAsSlices() (needs the full Slice type)
#include "bertini2/function_tree/find.hpp"
#include "bertini2/function_tree/canonical_encoding.hpp"  // exact-value identity (issue #391)

#include <algorithm>
#include <sstream>
#include <utility>

template<typename NumT> using Vec = bertini::Vec<NumT>;
template<typename NumT> using Mat = bertini::Mat<NumT>;
using Nd = std::shared_ptr<bertini::node::Node>;

BOOST_CLASS_EXPORT(bertini::System)



namespace bertini
{

    using namespace bertini::node;

    void swap(System & a, System & b)
    {
        using std::swap;

        swap(a.ungrouped_variables_,b.ungrouped_variables_);
        swap(a.variable_groups_,b.variable_groups_);
        swap(a.hom_variable_groups_,b.hom_variable_groups_);
        swap(a.homogenizing_variables_,b.homogenizing_variables_);
        swap(a.pre_homogenization_functions_,b.pre_homogenization_functions_);

        // swap is a hand-maintained mirror of the members, as the copy constructor is: these two
        // were missing, so a System that was MOVED or assigned lost its auxiliary declarations.
        // A function returning a System by value moves it whenever the copy cannot be elided,
        // which is how MakeStraightLineHomotopy came to hand back a homotopy judged on every coordinate.
        swap(a.auxiliary_variable_groups_,b.auxiliary_variable_groups_);
        swap(a.auxiliary_coordinates_,b.auxiliary_coordinates_);

        swap(a.time_order_of_variable_groups_,b.time_order_of_variable_groups_);

        swap(a.have_path_variable_,b.have_path_variable_);
        swap(a.path_variable_,b.path_variable_);

        swap(a.have_ordering_,b.have_ordering_);
        swap(a.variable_ordering_,b.variable_ordering_);

        swap(a.parameters_,b.parameters_);
        swap(a.parameter_values_,b.parameter_values_);
        swap(a.parameter_has_value_,b.parameter_has_value_);
        swap(a.num_parameters_without_a_value_,b.num_parameters_without_a_value_);

        // the polynomial path (functions / derivatives / SLP / eval+deriv method) lives in blocks_
        swap(a.blocks_,b.blocks_);
        swap(a.is_differentiated_,b.is_differentiated_);

        swap(a.is_patched_,b.is_patched_);
        swap(a.patch_,b.patch_);
    }

    // construct from a list of functions, auto-discovering the variables
    System::System(std::vector<Nd> const& functions) : System()
    {
        AddFunctions(functions);
        AddVariableGroup( node::GatherVariables(functions) );
    }

    // the copy constructor
    System::System(System const& other) : System()
    {
        ungrouped_variables_ = other.ungrouped_variables_;
        variable_groups_  = other.variable_groups_;
        hom_variable_groups_ =  other.hom_variable_groups_;
        homogenizing_variables_ = other.homogenizing_variables_;
        // this copy constructor is a hand-maintained mirror of the members, like serialize and
        // the canonical encoder: a member added to the class and not added here is silently
        // dropped by every copy, and Clone is a copy (b2#403 was found exactly this way -- the
        // auxiliary coordinates reached the solver's target as an empty set)
        auxiliary_variable_groups_ = other.auxiliary_variable_groups_;
        auxiliary_coordinates_ = other.auxiliary_coordinates_;
        have_path_variable_ = other.have_path_variable_;
        path_variable_ = other.path_variable_;
        parameters_ = other.parameters_;
        parameter_values_ = other.parameter_values_;
        parameter_has_value_ = other.parameter_has_value_;
        num_parameters_without_a_value_ = other.num_parameters_without_a_value_;

        patch_ = other.patch_;
        is_patched_ = other.is_patched_;

        is_differentiated_ = other.is_differentiated_;

        time_order_of_variable_groups_ = other.time_order_of_variable_groups_;

        pre_homogenization_functions_ = other.pre_homogenization_functions_;

        current_variable_values_ = other.current_variable_values_;

        variable_ordering_ = other.variable_ordering_;
        have_ordering_ =  other.have_ordering_;

        // the polynomial path (functions / subfunctions / derivatives / SLP) lives in blocks_
        blocks_ = other.blocks_;

        // // now to do the members which are not simply copied
        // constant_subfunctions_.resize(other.constant_subfunctions_.size());
        // for (unsigned ii = 0; ii < constant_subfunctions_.size(); ++ii)
        //  constant_subfunctions_[ii] = Function::Make(other.constant_subfunctions_[ii]->EntryNode());

        // subfunctions_.resize(other.subfunctions_.size());
        // for (unsigned ii = 0; ii < subfunctions_.size(); ++ii)
        //  subfunctions_[ii] = Function::Make(other.subfunctions_[ii]->EntryNode());

        // functions_.resize(other.functions_.size());
        // for (unsigned ii = 0; ii < functions_.size(); ++ii)
        //  functions_[ii] = Function::Make(other.functions_[ii]->EntryNode());
    }

    // the assignment operator
    System& System::operator=(const System & other)
    {
        *this = System(other);
        return *this;
    }


    /////////
    //
    //  getters
    //
    /////////////////


    size_t System::NumNaturalFunctions() const
    {
        size_t n = 0;
        for (auto const& blk : blocks_)
            n += std::visit([](auto const& b){ return b.NumFunctions(); }, blk);
        return n;
    }


    size_t System::NumVariables() const
    {
        return NumHomVariables() + NumNaturalVariables();
    }

    size_t System::NumNaturalVariables() const
    {
        size_t num_vars = 0;

        for (const auto& iter : variable_groups_)
            num_vars += iter.size();
        for (const auto& iter : hom_variable_groups_)
            num_vars += iter.size();
        num_vars += ungrouped_variables_.size();

        return num_vars;
    }

    // ---- auxiliary coordinates: the ones left out of every judgement (b2#403) ----

    namespace {

    /// \brief Refuse a set of auxiliary coordinates that would leave nothing to judge.
    void RefuseIfNothingWouldRemain(size_t num_auxiliary, size_t num_coordinates)
    {
        if (num_coordinates > 0 && num_auxiliary >= num_coordinates)
            throw InvalidArgument("refusing to make every coordinate auxiliary: a point with "
                                     "nothing to judge would be unconditionally finite and real, "
                                     "which is not a verdict this library should render");
    }

    } // unnamed namespace

    void System::SetAuxiliaryVariableGroups(std::vector<unsigned> groups)
    {
        std::sort(groups.begin(), groups.end());
        groups.erase(std::unique(groups.begin(), groups.end()), groups.end());

        auto const num_groups = static_cast<unsigned>(time_order_of_variable_groups_.size());
        for (auto g : groups)
            if (g >= num_groups)
                throw std::out_of_range("SetAuxiliaryVariableGroups: this system has no variable group "
                                        + std::to_string(g));

        auto const kept = auxiliary_variable_groups_;
        auxiliary_variable_groups_ = std::move(groups);
        try
        {
            RefuseIfNothingWouldRemain(NumAuxiliaryCoordinates(), NumNaturalVariables());
        }
        catch (...)
        {
            auxiliary_variable_groups_ = kept;
            throw;
        }
    }


    void System::SetAuxiliaryCoordinates(std::vector<unsigned> coordinates)
    {
        std::sort(coordinates.begin(), coordinates.end());
        coordinates.erase(std::unique(coordinates.begin(), coordinates.end()), coordinates.end());

        auto const num_coordinates = static_cast<unsigned>(NumNaturalVariables());
        for (auto c : coordinates)
            if (c >= num_coordinates)
                throw std::out_of_range("SetAuxiliaryCoordinates: this system has no coordinate "
                                        + std::to_string(c) + " (it has "
                                        + std::to_string(num_coordinates) + ")");

        auto const kept = auxiliary_coordinates_;
        auxiliary_coordinates_ = std::move(coordinates);
        try
        {
            RefuseIfNothingWouldRemain(NumAuxiliaryCoordinates(), NumNaturalVariables());
        }
        catch (...)
        {
            auxiliary_coordinates_ = kept;
            throw;
        }
    }


    bool System::CoordinateIsAuxiliary(unsigned index) const
    {
        for (auto c : auxiliary_coordinates_)
            if (c == index)
                return true;
        for (auto g : auxiliary_variable_groups_)
        {
            auto const span = SpanOfGroup(g);
            if (index >= span.first && index < span.first + span.second)
                return true;
        }
        return false;
    }


    size_t System::NumAuxiliaryCoordinates() const
    {
        size_t n = 0;
        for (unsigned k = 0; k < NumNaturalVariables(); ++k)
            if (CoordinateIsAuxiliary(k))
                ++n;
        return n;
    }


    size_t System::NumHomVariables() const
    {
        return homogenizing_variables_.size();
    }

    size_t System::NumTotalVariableGroups() const
    {
        return NumVariableGroups() + NumHomVariableGroups();
    }

    size_t System::NumVariableGroups() const
    {
        return variable_groups_.size();
    }

    size_t System::NumUngroupedVariables() const
    {
        return ungrouped_variables_.size();
    }


    size_t System::NumHomVariableGroups() const
    {
        return hom_variable_groups_.size();
    }


    size_t System::NumConstants() const
    {
        return PolyBlockPtr() ? PolyBlockPtr()->NumConstants() : 0;
    }

    size_t System::NumParameters() const
    {
        return parameters_.size();
    }

    VariableGroup const& System::Parameters() const
    {
        return parameters_;
    }

    bool System::HasEveryParameterValue() const
    {
        if (num_parameters_without_a_value_ != 0)
            return false;
        for (auto const& block : blocks_)
        {
            if (auto const* linear = std::get_if<blocks::LinearFormsBlock>(&block))
                if (!linear->HasCoefficients())
                    return false;
            if (auto const* moving = std::get_if<blocks::MovingLinearFormsBlock>(&block))
                if (!moving->HasEveryValue())
                    return false;
        }
        return true;
    }


    void System::ForgetParameters()
    {
        ThrowIfSealed("ForgetParameters");
        parameters_.clear();
        parameter_values_.clear();
        parameter_has_value_.clear();
        num_parameters_without_a_value_ = 0;
        InvalidateDifferentiation();
    }

    size_t System::ParameterIndex(Var const& v) const
    {
        for (size_t ii = 0; ii < parameters_.size(); ++ii)
            if (parameters_[ii] == v)
                return ii;
        return parameters_.size();
    }

    bool System::HasParameterValue(Var const& parameter) const
    {
        auto const index = ParameterIndex(parameter);
        if (index == parameters_.size())
            throw InvalidArgument("'" + (parameter ? parameter->name() : std::string("(null)"))
                                  + "' is not a parameter of this system");
        return parameter_has_value_[index] != 0;
    }

    ExactNumber const& System::ParameterValue(Var const& parameter) const
    {
        if (!HasParameterValue(parameter))
            throw InvalidOperation("the parameter '" + parameter->name() + "' has no value; give it one with "
                                   "Specialize or SetParameterValues");
        return parameter_values_[ParameterIndex(parameter)];
    }

    void System::RequireEveryParameterValue() const
    {
        for (size_t ii = 0; ii < parameters_.size(); ++ii)
            if (!parameter_has_value_[ii])
                throw InvalidOperation("this system cannot be evaluated: its parameter '" + parameters_[ii]->name()
                                       + "' has no value.  Give it one with Specialize or SetParameterValues");
    }

    void System::RequireEveryVariableHasARole() const
    {
        for (auto const& v : node::GatherVariables(PolyFunctions()))
            if (Role(v).empty())
                throw InvalidOperation("the variable '" + v->name() + "' appears in a function of this system "
                    "and has no role in it.  Put it in a variable group (AddVariableGroup), make it a parameter "
                    "(AddParameter), or make it the path variable (AddPathVariable)");
    }

    std::string System::Role(Var const& v) const
    {
        auto in = [&v](VariableGroup const& g) {
            for (auto const& u : g)
                if (u == v)
                    return true;
            return false;
        };
        for (auto const& g : variable_groups_)
            if (in(g))
                return "it is in a variable group";
        for (auto const& g : hom_variable_groups_)
            if (in(g))
                return "it is in a homogeneous variable group";
        if (in(ungrouped_variables_))
            return "it is an ungrouped variable";
        if (in(homogenizing_variables_))
            return "it is a homogenizing variable";
        if (have_path_variable_ && path_variable_ == v)
            return "it is the path variable";
        if (in(parameters_))
            return "it is a parameter";
        return {};
    }


    size_t System::NumTotalFunctions() const
    {
        return NumNaturalFunctions() + NumPatches();
    }




    void System::Differentiate() const
    {
        // push the System's variable ordering / path variable / auto-simplify into the
        // polynomial block, then let each block differentiate itself (the polynomial block
        // builds its derivatives + compiles its SLP; structured blocks are analytic no-ops).
        SyncPolyBlock();
        for (auto const& blk : BlocksOfTheWholeSystem())
            std::visit([](auto const& b){ b.Differentiate(); }, blk);
        is_differentiated_ = true;
    }

    std::vector< Nd > System::GetSpaceDerivatives() const
    {
        SyncPolyBlock();
        if (auto* p = PolyBlockPtr())
            return p->GetSpaceDerivatives();
        return {};
    }

    std::vector< Nd > System::GetTimeDerivatives() const
    {
        SyncPolyBlock();
        if (auto* p = PolyBlockPtr())
            return p->GetTimeDerivatives();
        return {};
    }


    NodeMatrix SymbolicJacobian(std::vector<Nd> const& functions, VariableGroup const& variables)
    {
        NodeMatrix J;
        J.rows = functions.size();
        J.cols = variables.size();
        J.entries.reserve(J.rows * J.cols);
        node::DerivativeScope shared_derivatives;   // subexpressions the functions share, once
        for (auto const& f : functions)
            for (auto const& v : variables)
                J.entries.push_back(f->Differentiate(v));   // J[i,j] = d f_i / d v_j, row-major
        return J;
    }


    NodeMatrix System::SymbolicJacobian(bool usercoordinates) const
    {
        if (usercoordinates)
        {
            // Differentiate the functions as the user authored them (natural, pre-homogenization
            // if the system has since been homogenized) w.r.t. the user-declared variables.  The
            // solver-added homogenizing variables never appear; patches are omitted.
            std::vector<Nd> funcs = NaturalFunctionsInUserCoordinates();
            VariableGroup vars;
            for (auto const& g : variable_groups_)
                for (auto const& v : g) vars.push_back(v);
            for (auto const& g : hom_variable_groups_)
                for (auto const& v : g) vars.push_back(v);
            for (auto const& v : ungrouped_variables_) vars.push_back(v);
            return bertini::SymbolicJacobian(funcs, vars);
        }

        // Internal coordinates: differentiate the functions as currently stored (possibly
        // homogenized) w.r.t. the full variable ordering (homogenizing variables included), then
        // append the patch's Jacobian rows (the patch is linear, so its rows are constant).
        std::vector<Nd> funcs = NaturalFunctionsAsNodes();
        VariableGroup const& vars = Variables();
        NodeMatrix J = bertini::SymbolicJacobian(funcs, vars);

        if (is_patched_)
        {
            auto const& coeffs = patch_.Coefficients();         // one Vec<complex_mp> per group
            auto const& sizes  = patch_.VariableGroupSizes();   // sizes line up with the ordering
            size_t const ncols = J.cols;
            Nd const zero = Integer::Make(0);
            unsigned counter = 0;                               // walks the variable ordering, as Patch::EvalInPlace does
            for (size_t ii = 0; ii < sizes.size(); ++ii)
            {
                std::vector<Nd> row(ncols, zero);
                for (unsigned jj = 0; jj < sizes[ii]; ++jj)
                {
                    row[counter] = Complex::Make(coeffs[ii](static_cast<Eigen::Index>(jj)));
                    ++counter;
                }
                for (auto const& e : row) J.entries.push_back(e);
                ++J.rows;
            }
        }
        return J;
    }

    void System::Homogenize()
    {
        ThrowIfSealed("Homogenize");

        // first some checks to make sure the system is compatible with the act of homogenization
        //
        //  a system must be:
        //    * homogeneous already with respect to the homogeneous variable groups
        //    * polynomial
        //    * not partially homogenized, in the sense that some groups have been homogenized, and others haven't
        //
        //
        for (const auto& curr_var_gp : hom_variable_groups_)
            for (auto const& b : blocks_)
                if (!std::visit([&](auto const& blk){ return blk.IsHomogeneous(curr_var_gp); }, b))
                    throw UnsuitableSystem("inhomogeneous function, with homogeneous variable group");

        if (!IsPolynomial())
            throw UnsuitableSystem("trying to homogenize a non-polynomial system.");

        // A blend's operands are shared_ptr<const System>: fixed at construction and not ours to
        // homogenize (ADR-0020, ADR-0026).  BlendBlock::Homogenize is therefore a no-op -- which
        // is right, but silently doing the OTHER blocks and the variable group leaves a system
        // whose parts disagree about how many variables there are: it reports the new count,
        // evaluates against the old, and says nothing until the first evaluation fails with a
        // message about variable counts that does not name the mistake (b2#463).  Refuse instead,
        // and say where homogenizing actually belongs.
        for (auto const& b : blocks_)
            if (std::holds_alternative<blocks::BlendBlock<System>>(b))
                throw InvalidOperation("trying to homogenize a system that contains a blend "
                    "block (a homotopy).  A blend's operand systems are fixed when it is built and "
                    "cannot be homogenized afterwards, so homogenizing this system would convert "
                    "its other blocks and leave the blend describing different variables.  "
                    "Homogenize the operand systems BEFORE building the homotopy from them -- "
                    "which is what ZeroDimSolver does, and what the projectivize option on the "
                    "homotopy builders does for you.");

        bool already_had_homvars = NumHomVariables()!=0;

        if (already_had_homvars && NumHomVariables()!=NumVariableGroups())
            throw InvalidOperation("size mismatch on number of homogenizing variables and number of variable groups");

        // idempotency: homogenizing an already-homogenized system must be a no-op.
        // without this, a second call re-homogenizes each function with respect to
        // the group INCLUDING its homogenizing variable, inflating degrees (observed
        // 2026-06-06: degrees (2,1) -> (3,2), turning a 2-path TD into a 6-path one).
        if (already_had_homvars && IsHomogeneous())
            return;

        if (!already_had_homvars)
        {
            // snapshot the natural (affine) functions before any block homogenizes itself, so
            // SymbolicJacobian(usercoordinates=true) can differentiate them without the
            // homogenizing variables ever appearing.  Immutable nodes -> shared ownership, free.
            // Must precede the resize below: resizing homogenizing_variables_ would make the
            // variable ordering include an (empty) homogenizing slot, which the structured
            // blocks' node-expansion rejects as a variable-count mismatch.
            pre_homogenization_functions_ = FunctionsRememberedBeforeHomogenizing();
            homogenizing_variables_.resize(NumVariableGroups());
        }




        auto PushFront = [&](auto & container, auto item){
            container.push_back(item);
            std::rotate(container.rbegin(), container.rbegin() + 1, container.rend());
        };




        auto group_counter = 0;
        for (auto curr_var_gp = variable_groups_.begin(); curr_var_gp!=variable_groups_.end(); curr_var_gp++)
        {
            std::stringstream converter;
            converter << "HOM_VAR_" << group_counter;

            if (already_had_homvars){
                Var hom_var = homogenizing_variables_[static_cast<size_t>(group_counter)];
                VariableGroup temp_group = *curr_var_gp;

                PushFront(temp_group, hom_var);

                // every block homogenizes itself w.r.t. this group: the polynomial block walks
                // its trees, structured blocks fold the constant onto the homogenizing variable.
                for (auto& b : blocks_)
                    std::visit([&](auto& blk){ blk.Homogenize(temp_group, hom_var); }, b);
            }
            else
            {
                Var hom_var = Variable::Make(converter.str());
                homogenizing_variables_[static_cast<size_t>(group_counter)] = hom_var;
                for (auto& b : blocks_)
                    std::visit([&](auto& blk){ blk.Homogenize(*curr_var_gp, hom_var); }, b);
            }

            group_counter++;
        }

        InvalidateDifferentiation();
        have_ordering_ = false;

        #ifndef BERTINI_DISABLE_ASSERTS
        assert(homogenizing_variables_.size() == variable_groups_.size());
        #endif
    }


    void System::Homogenize(VariableGroup const& provided_hom_vars)
    {
        ThrowIfSealed("Homogenize");
        // Like Homogenize(), but adopt the supplied homogenizing variables (one per affine variable
        // group, in group order) instead of minting fresh ones.  Mirrors Homogenize()'s
        // fresh-system branch exactly; the only difference is where the hom var comes from.
        for (const auto& curr_var_gp : hom_variable_groups_)
            for (auto const& b : blocks_)
                if (!std::visit([&](auto const& blk){ return blk.IsHomogeneous(curr_var_gp); }, b))
                    throw UnsuitableSystem("inhomogeneous function, with homogeneous variable group");

        if (!IsPolynomial())
            throw UnsuitableSystem("trying to homogenize a non-polynomial system.");

        if (NumHomVariables()!=0)
            throw InvalidOperation("Homogenize(provided homogenizing variables): system is already homogenized.");

        if (provided_hom_vars.size()!=NumVariableGroups())
            throw InvalidArgument("Homogenize(provided homogenizing variables): need exactly one homogenizing variable per affine variable group.");

        // snapshot the natural (affine) functions before homogenizing (see Homogenize()); must
        // precede the resize so the ordering does not yet include an empty homogenizing slot.
        pre_homogenization_functions_ = FunctionsRememberedBeforeHomogenizing();
        homogenizing_variables_.resize(NumVariableGroups());

        auto group_counter = 0;
        for (auto curr_var_gp = variable_groups_.begin(); curr_var_gp!=variable_groups_.end(); curr_var_gp++)
        {
            Var hom_var = provided_hom_vars[static_cast<size_t>(group_counter)];
            homogenizing_variables_[static_cast<size_t>(group_counter)] = hom_var;
            for (auto& b : blocks_)
                std::visit([&](auto& blk){ blk.Homogenize(*curr_var_gp, hom_var); }, b);
            group_counter++;
        }

        InvalidateDifferentiation();
        have_ordering_ = false;

        #ifndef BERTINI_DISABLE_ASSERTS
        assert(homogenizing_variables_.size() == variable_groups_.size());
        #endif
    }




    bool System::IsHomogeneous() const
    {
        auto PushFront = [&](auto & container, auto item){
            container.push_back(item);
            std::rotate(container.rbegin(), container.rbegin() + 1, container.rend());
        };


        bool have_homvars = NumHomVariables()!=0;

        if (NumHomVariables()!=NumVariableGroups())
            return false;

        auto const& blocks = BlocksOfTheWholeSystem();
        auto all_blocks_homogeneous = [&](VariableGroup const& tempvars) -> bool {
            for (auto const& b : blocks)
                if (!std::visit([&](auto const& blk){ return blk.IsHomogeneous(tempvars); }, b))
                    return false;
            return true;
        };

        auto counter = 0;
        for (const auto& vars : variable_groups_)
        {
            auto tempvars = vars;
            if (have_homvars)
                PushFront(tempvars, homogenizing_variables_[static_cast<size_t>(counter)]);
            counter++;
            if (!all_blocks_homogeneous(tempvars))
                return false;
        }
        for (const auto& vars : hom_variable_groups_)
            if (!all_blocks_homogeneous(vars))
                return false;
        if (NumUngroupedVariables()>0)
            if (!all_blocks_homogeneous(ungrouped_variables_))
                return false;
        return true;
    }


    bool System::HasBranchCutOperation() const
    {
        if (!is_differentiated_)
            Differentiate();     // compiles each block's program, which is what the blocks read
        for (auto const& b : blocks_)
            if (std::visit([](auto const& blk){ return blk.HasBranchCutOperation(); }, b))
                return true;
        return false;
    }


    bool System::HasTranscendentalOperation() const
    {
        if (!is_differentiated_)
            Differentiate();     // compiles each block's program, which is what the blocks read
        for (auto const& b : blocks_)
            if (std::visit([](auto const& blk){ return blk.HasTranscendentalOperation(); }, b))
                return true;
        return false;
    }


    bool System::IntervalEvaluationMetBranchCut() const
    {
        for (auto const& b : blocks_)
            if (std::visit([](auto const& blk){ return blk.IntervalEvaluationMetBranchCut(); }, b))
                return true;
        return false;
    }


    bool System::IsPolynomial() const
    {

        auto PushFront = [&](auto & container, auto item){
            container.push_back(item);
            std::rotate(container.rbegin(), container.rbegin() + 1, container.rend());
        };



        bool have_homvars = NumHomVariables()!=0;
        if (have_homvars && NumHomVariables()!=NumVariableGroups())
            throw InvalidOperation("trying to check polynomiality on a partially-formed system.  mismatch between number of homogenizing variables, and number of variable groups");

        auto const& blocks = BlocksOfTheWholeSystem();
        auto all_blocks_polynomial = [&](VariableGroup const& tempvars) -> bool {
            for (auto const& b : blocks)
                if (!std::visit([&](auto const& blk){ return blk.IsPolynomial(tempvars); }, b))
                    return false;
            return true;
        };

        auto counter = 0;
        for (const auto& vars : variable_groups_)
        {
            auto tempvars = vars;
            if (have_homvars)
                PushFront(tempvars,homogenizing_variables_[static_cast<size_t>(counter)]);
            counter++;
            if (!all_blocks_polynomial(tempvars))
                return false;
        }
        for (const auto& vars : hom_variable_groups_)
            if (!all_blocks_polynomial(vars))
                return false;

        // Ungrouped variables are variables.  Asking only about the declared groups reports a
        // system polynomial when it is not: a variable outside every group has degree 0 with
        // respect to every group (UnaryOperator::Degree returns 0 when its operand does), so
        // sin(t)*x^2 with t ungrouped reported degree 2 in {x} and claimed to be polynomial,
        // and a system with NO variable groups at all was vacuously polynomial whatever it
        // contained.  IsHomogeneous already checks the ungrouped variables; this did not.
        // Every guard built on this check inherited the hole, including the zero-dim solver's
        // refusal of non-polynomial systems and the adaptive-precision refusal below it.
        if (!ungrouped_variables_.empty() && !all_blocks_polynomial(ungrouped_variables_))
            return false;

        return true;
    }








    ////////////////////
    //
    //  Adders
    //
    //////////////////////





    namespace {
        /// The name a block has; empty for the polynomial block, which has none.
        std::string Name(Block const& block)
        {
            return std::visit([](auto const& b) -> std::string {
                using B = std::decay_t<decltype(b)>;
                if constexpr (std::is_same_v<B, blocks::PolynomialBlock>)
                    return std::string();
                else
                    return b.Name();
            }, block);
        }

        /// A slice of a system in words, for a message.
        std::string DescribeForAMessage(SliceValuedParameter const& parameter)
        {
            return parameter.HasName() ? "the slice '" + parameter.Name() + "'"
                                       : "the slice at place " + std::to_string(parameter.Place());
        }
    }


    namespace {
        /// Refuse to give a variable a second role in a system.
        void RefuseASecondRole(std::string const& role, System::Var const& v, std::string const& operation)
        {
            if (!role.empty())
                throw InvalidArgument(operation + ": the variable '" + v->name() + "' already has a role in this "
                                      "system (" + role + "), and a variable has one role in a system");
        }
    }

    void System::AddVariableGroup(VariableGroup const& v)
    {
        ThrowIfSealed("AddVariableGroup");
        for (auto const& var : v)
        {
            if (var && ParameterIndex(var) != parameters_.size())
                RefuseASecondRole("it is a parameter", var, "AddVariableGroup");
            RefuseAVariableNamedAsABlock(var, "AddVariableGroup");
        }
        variable_groups_.push_back(v);
        InvalidateDifferentiation();
        have_ordering_ = false;
        is_patched_ = false;
        time_order_of_variable_groups_.push_back( VariableGroupType::Affine);
    }




    void System::SetVariableGroups(std::vector<VariableGroup> const& groups)
    {
        ThrowIfSealed("SetVariableGroups");
        // clear the existing variable structure, but preserve the path variable.
        ungrouped_variables_.clear();
        variable_groups_.clear();
        hom_variable_groups_.clear();
        homogenizing_variables_.clear();
        time_order_of_variable_groups_.clear();

        // install the supplied groups as affine variable groups.  AddVariableGroup
        // takes care of the FIFO time-ordering entries and resets the relevant flags.
        for (auto const& g : groups)
            AddVariableGroup(g);

        InvalidateDifferentiation();
        have_ordering_ = false;
        is_patched_ = false;
    }




    void System::AddHomVariableGroup(VariableGroup const& v)
    {
        ThrowIfSealed("AddHomVariableGroup");
        for (auto const& var : v)
        {
            if (var && ParameterIndex(var) != parameters_.size())
                RefuseASecondRole("it is a parameter", var, "AddHomVariableGroup");
            RefuseAVariableNamedAsABlock(var, "AddHomVariableGroup");
        }
        hom_variable_groups_.push_back(v);
        InvalidateDifferentiation();
        have_ordering_ = false;
        is_patched_ = false;
        time_order_of_variable_groups_.push_back( VariableGroupType::Homogeneous);
    }





    void System::AddUngroupedVariable(Var const& v)
    {
        ThrowIfSealed("AddUngroupedVariable");
        if (v && ParameterIndex(v) != parameters_.size())
            RefuseASecondRole("it is a parameter", v, "AddUngroupedVariable");
        RefuseAVariableNamedAsABlock(v, "AddUngroupedVariable");
        ungrouped_variables_.push_back(v);
        InvalidateDifferentiation();
        have_ordering_ = false;
        is_patched_ = false;
        time_order_of_variable_groups_.push_back( VariableGroupType::Ungrouped);
    }




    void System::AddUngroupedVariables(VariableGroup const& v)
    {
        ThrowIfSealed("AddUngroupedVariables");
        for (auto const& var : v)
        {
            if (var && ParameterIndex(var) != parameters_.size())
                RefuseASecondRole("it is a parameter", var, "AddUngroupedVariables");
            RefuseAVariableNamedAsABlock(var, "AddUngroupedVariables");
        }
        ungrouped_variables_.insert( ungrouped_variables_.end(), v.begin(), v.end() );
        InvalidateDifferentiation();
        have_ordering_ = false;
        is_patched_ = false;
        time_order_of_variable_groups_.insert(time_order_of_variable_groups_.end(), v.size(), VariableGroupType::Ungrouped);
    }




    void System::AddParameter(Var const& parameter)
    {
        AddParameters(VariableGroup{parameter});
    }


    void System::AddParameters(VariableGroup const& parameters)
    {
        ThrowIfSealed("AddParameters");
        // refuse the whole request before adding any of it
        for (size_t ii = 0; ii < parameters.size(); ++ii)
        {
            auto const& p = parameters[ii];
            if (!p)
                throw InvalidArgument("AddParameters: a parameter is null");
            RefuseASecondRole(Role(p), p, "AddParameters");
            RefuseAVariableNamedAsABlock(p, "AddParameters");
            for (size_t jj = 0; jj < ii; ++jj)
                if (parameters[jj] == p)
                    throw InvalidArgument("AddParameters: the variable '" + p->name() + "' is given twice");
        }
        for (auto const& p : parameters)
        {
            parameters_.push_back(p);
            parameter_values_.emplace_back();   // a placeholder; never read
            parameter_has_value_.push_back(0);
            ++num_parameters_without_a_value_;
        }
        InvalidateDifferentiation();
    }


    void System::SetParameterValues(ParameterValues const& values)
    {
        ThrowIfSealed("SetParameterValues");
        // refuse the whole request before taking any of it
        for (auto const& entry : values.Entries())
            if (ParameterIndex(entry.first) == parameters_.size())
                throw InvalidArgument("SetParameterValues: '" + entry.first->name() + "' is not a parameter of this system");

        // each slice as this system would hold it, checked against the parameter it is for
        std::vector<Mat<complex_mp>> slice_coefficients;
        for (auto const& entry : values.SliceEntries())
        {
            auto const* block = SliceBlock(entry.first);
            if (!block)
                throw InvalidArgument("SetParameterValues: " + DescribeForAMessage(entry.first)
                                      + " is not a slice of this system");
            auto const& slice = entry.second;
            if (slice.Variables() != VariablesOfASlice())
                throw InvalidArgument("SetParameterValues: " + DescribeForAMessage(entry.first)
                                      + " takes a slice of this system's variables, in their order, and was "
                                        "given a slice of other variables");
            if (!entry.first.IsPart())
            {
                if (slice.Dimension() != block->NumFunctions())
                    throw InvalidArgument("SetParameterValues: " + DescribeForAMessage(entry.first) + " takes a slice of "
                                          + std::to_string(block->NumFunctions()) + " linear forms, and was given one of "
                                          + std::to_string(slice.Dimension()));
                slice_coefficients.push_back(BlockOfASlice(slice, "SetParameterValues").Coefficients());
                continue;
            }

            // some rows of the slice: the slice it has now, with those rows replaced
            auto const& rows = entry.first.PartRows();
            if (slice.Dimension() != rows.size())
                throw InvalidArgument("SetParameterValues: " + std::to_string(rows.size()) + " rows of "
                                      + DescribeForAMessage(entry.first) + " are named, and a slice of "
                                      + std::to_string(slice.Dimension()) + " linear forms was given for them");
            if (!block->HasCoefficients())
                throw InvalidOperation("SetParameterValues: " + DescribeForAMessage(entry.first) + " has no value yet, so "
                                       "some of its rows cannot be replaced.  Give it a whole slice first");
            for (auto const row : rows)
                if (row >= block->NumFunctions())
                    throw InvalidArgument("SetParameterValues: row " + std::to_string(row) + " is not one of the "
                                          + std::to_string(block->NumFunctions()) + " linear forms of "
                                          + DescribeForAMessage(entry.first));
            Mat<complex_mp> replaced = SliceCoefficientsInUserCoordinates(*block);
            for (size_t ii = 0; ii < rows.size(); ++ii)
                replaced.row(static_cast<Eigen::Index>(rows[ii])) = slice.Coefficients().row(static_cast<Eigen::Index>(ii));
            slice_coefficients.push_back(
                BlockOfASlice(Slice::FromCoefficients(VariablesOfASlice(), replaced, /*homogeneous=*/false),
                              "SetParameterValues").Coefficients());
        }

        for (auto const& entry : values.Entries())
        {
            auto const index = ParameterIndex(entry.first);
            parameter_values_[index] = entry.second;
            if (!parameter_has_value_[index])
            {
                parameter_has_value_[index] = 1;
                --num_parameters_without_a_value_;
            }
        }
        for (size_t ii = 0; ii < values.SliceEntries().size(); ++ii)
            SliceBlock(values.SliceEntries()[ii].first)->SetCoefficients(slice_coefficients[ii]);
        PushParameterValuesToPolyBlock();
    }


    void System::SetParameterValues(Vec<complex_mp> const& values)
    {
        ThrowIfSealed("SetParameterValues");
        if (values.size() != static_cast<Eigen::Index>(parameters_.size()))
            throw InvalidArgument("SetParameterValues: " + std::to_string(values.size()) + " values given for "
                                  + std::to_string(parameters_.size()) + " parameters");
        for (size_t ii = 0; ii < parameters_.size(); ++ii)
        {
            parameter_values_[ii] = ExactNumber(values(static_cast<Eigen::Index>(ii)));
            parameter_has_value_[ii] = 1;
        }
        num_parameters_without_a_value_ = 0;
        PushParameterValuesToPolyBlock();
    }


    System System::Specialize(ParameterValues const& values) const
    {
        System specialized(*this);   // an unsealed copy: it shares the compiled program
        specialized.SetParameterValues(values);
        return specialized;
    }


    ////////////////////
    //
    //  Blocks with names, and slices
    //
    //////////////////////

    bool System::HasBlockNamed(std::string const& name) const
    {
        if (name.empty())
            return false;
        for (auto const& block : blocks_)
            if (Name(block) == name)
                return true;
        return false;
    }


    void System::RefuseABlockNameInUse(std::string const& name, std::string const& operation) const
    {
        if (name.empty())
            return;
        if (HasBlockNamed(name))
            throw InvalidArgument(operation + ": this system already has a block named '" + name
                                  + "'; give this one another name, or none");
        auto refuse_if_named = [&](VariableGroup const& group, char const* role)
        {
            for (auto const& v : group)
                if (v && v->name() == name)
                    throw InvalidArgument(operation + ": '" + name + "' is the name of " + role
                                          + " of this system, so a block cannot have it");
        };
        for (auto const& group : variable_groups_)
            refuse_if_named(group, "a variable");
        for (auto const& group : hom_variable_groups_)
            refuse_if_named(group, "a variable");
        refuse_if_named(ungrouped_variables_, "a variable");
        refuse_if_named(homogenizing_variables_, "a homogenizing variable");
        refuse_if_named(parameters_, "a parameter");
        if (have_path_variable_ && path_variable_ && path_variable_->name() == name)
            throw InvalidArgument(operation + ": '" + name + "' is the name of the path variable of this "
                                  "system, so a block cannot have it");
    }


    void System::RefuseAVariableNamedAsABlock(Var const& v, std::string const& operation) const
    {
        if (v && HasBlockNamed(v->name()))
            throw InvalidArgument(operation + ": this system has a block named '" + v->name()
                                  + "', so a variable of it cannot have that name");
    }


    void System::AddBlock(Block b)
    {
        ThrowIfSealed("AddBlock");
        RefuseABlockNameInUse(Name(b), "AddBlock");
        blocks_.push_back(std::move(b));
    }


    void System::AddBlock(Block b, std::string const& name)
    {
        ThrowIfSealed("AddBlock");
        std::visit([&name](auto& block) {
            using B = std::decay_t<decltype(block)>;
            if constexpr (std::is_same_v<B, blocks::PolynomialBlock>)
            {
                if (!name.empty())
                    throw InvalidArgument("AddBlock: the polynomial block holds the system's functions and has no name");
            }
            else
                block.Name(name);
        }, b);
        AddBlock(std::move(b));
    }


    VariableGroup System::VariablesOfASlice() const
    {
        if (NumHomVariables() == 0)
            return Variables();
        // A homogenized system: a slice is written over the variables before the homogenizing
        // one was added.  A linear-forms block folds its constants onto one homogenizing variable.
        if (NumVariableGroups() != 1)
            throw NotSupported("a slice of a homogenized system with multiple affine variable groups is not yet supported");
        return VariableGroups()[0];
    }


    blocks::LinearFormsBlock System::BlockOfASlice(Slice const& slice, std::string const& operation) const
    {
        // If the system has been homogenized (it has minted homogenizing variables), a freshly
        // added block is NOT homogenized by the system, so the slice's constant terms are folded
        // onto the homogenizing variable here, exactly as System::Homogenize did to the system's
        // other blocks.  Otherwise (an affine system, or a born-projective system whose
        // homogeneous variable group carries no separate homogenizing variable) the slice is
        // taken as authored.
        if (NumHomVariables() == 0)
        {
            // The block's columns are indexed by the system's variable ordering; if the counts
            // disagree the matrix-vector product is meaningless.
            if (slice.NumVariables() != NumVariables())
                throw InvalidArgument(operation + ": a slice on " + std::to_string(slice.NumVariables())
                                      + " variables does not fit a system on " + std::to_string(NumVariables())
                                      + " variables; build the slice over the system's variables");
            return slice.AsLinearFormsBlock();
        }

        if (NumVariableGroups() != 1)
            throw NotSupported(operation + ": a slice of a homogenized system with multiple affine "
                               "variable groups is not yet supported");
        if (slice.NumVariables() != NumNaturalVariables())
            throw InvalidArgument(operation + ": a slice on " + std::to_string(slice.NumVariables())
                                  + " variables does not fit a homogenized system on "
                                  + std::to_string(NumNaturalVariables()) + " natural variables; build the slice "
                                    "over the system's (affine) variables before it was homogenized");

        blocks::LinearFormsBlock homogenized_block = slice.AsLinearFormsBlock();
        homogenized_block.Homogenize(VariableGroups()[0], HomogenizingVariables()[0]);
        return homogenized_block;
    }


    void System::AddSlice(Slice const& slice, std::string const& name)
    {
        ThrowIfSealed("AddSlice");
        auto block = BlockOfASlice(slice, "AddSlice");
        block.Name(name);
        block.IsParameter(true);
        AddBlock(std::move(block));
        if (NumHomVariables() != 0)   // its rows have a known form in user coordinates: the slice's
            pre_homogenization_functions_.insert(pre_homogenization_functions_.end(), slice.Dimension(),
                                                 Nd(node::Integer::Make(0)));
    }

    void System::AddSlice(Slice const& slice) { AddSlice(slice, std::string()); }


    void System::AddSliceOfDimension(unsigned dimension, std::string const& name)
    {
        ThrowIfSealed("AddSliceOfDimension");
        if (dimension == 0)
            throw InvalidArgument("AddSliceOfDimension: a slice has at least one linear form");
        // the shape a slice of this system has, homogenized if the system is
        auto block = blocks::LinearFormsBlock::WithNoCoefficients(VariablesOfASlice().size(), dimension);
        if (NumHomVariables() != 0)
            block.Homogenize(VariableGroups()[0], HomogenizingVariables()[0]);
        block.Name(name);
        AddBlock(std::move(block));
        if (NumHomVariables() != 0)
            pre_homogenization_functions_.insert(pre_homogenization_functions_.end(), dimension,
                                                 Nd(node::Integer::Make(0)));
    }

    void System::AddSliceOfDimension(unsigned dimension) { AddSliceOfDimension(dimension, std::string()); }


    size_t System::NumSlices() const
    {
        size_t count = 0;
        for (auto const& block : blocks_)
            if (auto const* linear = std::get_if<blocks::LinearFormsBlock>(&block))
                count += linear->IsParameter() ? 1 : 0;
        return count;
    }


    std::vector<SliceValuedParameter> System::Slices() const
    {
        std::vector<SliceValuedParameter> parameters;
        for (auto const& block : blocks_)
            if (auto const* linear = std::get_if<blocks::LinearFormsBlock>(&block))
                if (linear->IsParameter())
                    parameters.emplace_back(linear->Name(), parameters.size(),
                                            static_cast<unsigned>(linear->NumFunctions()), VariablesOfASlice());
        return parameters;
    }


    SliceValuedParameter System::SliceNamed(std::string const& name) const
    {
        for (auto const& parameter : Slices())
            if (parameter.HasName() && parameter.Name() == name)
                return parameter;
        throw InvalidArgument("SliceNamed: this system has no slice named '" + name + "'");
    }


    blocks::LinearFormsBlock const* System::SliceBlock(SliceValuedParameter const& parameter) const
    {
        size_t place = 0;
        for (auto const& block : blocks_)
            if (auto const* linear = std::get_if<blocks::LinearFormsBlock>(&block))
                if (linear->IsParameter())
                {
                    // a handle to some rows of a slice is found by the slice it is of
                    bool const is_this_one = (parameter.HasName() || linear->HasName())
                                                 ? parameter.Name() == linear->Name()
                                                 : parameter.Place() == place;
                    if (is_this_one)
                        return linear;
                    ++place;
                }
        return nullptr;
    }


    blocks::LinearFormsBlock* System::SliceBlock(SliceValuedParameter const& parameter)
    {
        return const_cast<blocks::LinearFormsBlock*>(std::as_const(*this).SliceBlock(parameter));
    }


    bool System::HasSliceValue(SliceValuedParameter const& parameter) const
    {
        auto const* block = SliceBlock(parameter);
        if (!block)
            throw InvalidArgument("HasSliceValue: " + DescribeForAMessage(parameter)
                                  + " is not a slice of this system");
        return block->HasCoefficients();
    }


    Slice System::SliceValue(SliceValuedParameter const& parameter) const
    {
        auto const* block = SliceBlock(parameter);
        if (!block)
            throw InvalidArgument("SliceValue: " + DescribeForAMessage(parameter)
                                  + " is not a slice of this system");
        if (!block->HasCoefficients())
            throw InvalidOperation("SliceValue: " + DescribeForAMessage(parameter) + " has no value yet.  "
                                   "Give it a slice with Specialize or SetParameterValues");
        auto const whole = Slice::FromCoefficients(VariablesOfASlice(), SliceCoefficientsInUserCoordinates(*block),
                                                   /*homogeneous=*/false);
        return parameter.IsPart() ? whole.Rows(parameter.PartRows()) : whole;
    }


    Mat<complex_mp> System::SliceCoefficientsInUserCoordinates(blocks::LinearFormsBlock const& block) const
    {
        auto const& M = block.Coefficients();
        if (!block.IsHomogenized())
            return M;

        // The block folded the constant terms onto the homogenizing variable, whose column is the
        // first: put them back as the trailing column, over the user's variables.
        Mat<complex_mp> augmented(M.rows(), M.cols());
        augmented.leftCols(M.cols() - 1) = M.rightCols(M.cols() - 1);
        augmented.col(M.cols() - 1) = M.col(0);
        return augmented;
    }


    void System::AdoptParametersFrom(System const& other, std::string const& operation)
    {
        ThrowIfSealed("AdoptParametersFrom");
        // refuse the whole request before taking any of it
        for (size_t ii = 0; ii < other.parameters_.size(); ++ii)
        {
            auto const& p = other.parameters_[ii];
            auto const index = ParameterIndex(p);
            if (index == parameters_.size())
                RefuseASecondRole(Role(p), p, operation);
            else if (parameter_has_value_[index] && other.parameter_has_value_[ii]
                     && !parameter_values_[index].IsIdenticalTo(other.parameter_values_[ii]))
                throw InvalidArgument(operation + ": the two systems give the parameter '" + p->name()
                                      + "' two different values");
        }

        for (size_t ii = 0; ii < other.parameters_.size(); ++ii)
        {
            auto const& p = other.parameters_[ii];
            if (ParameterIndex(p) == parameters_.size())
                AddParameter(p);
            if (other.parameter_has_value_[ii])
            {
                auto const index = ParameterIndex(p);
                parameter_values_[index] = other.parameter_values_[ii];
                if (!parameter_has_value_[index])
                {
                    parameter_has_value_[index] = 1;
                    --num_parameters_without_a_value_;
                }
            }
        }
        PushParameterValuesToPolyBlock();
    }










    void System::AddFunction(Nd const& N)
    {
        ThrowIfSealed("AddFunction");
        PolyBlock().AddFunction(N);
        InvalidateDifferentiation();
    }



    void System::AddFunctions(std::vector<Nd> const& v)
    {
        ThrowIfSealed("AddFunctions");
        for (auto const& f : v) PolyBlock().AddFunction(f);
        InvalidateDifferentiation();
    }






    void System::AddConstant(NE const& F)
    {
        ThrowIfSealed("AddConstant");
        PolyBlock().AddConstant(F);
        InvalidateDifferentiation();
    }






    std::set<std::string> System::VariableNameSet() const
    {
        std::set<std::string> names;
        auto add_group = [&names](VariableGroup const& g) {
            for (auto const& v : g)
                if (v)
                    names.insert(v->name());
        };
        add_group(ungrouped_variables_);
        for (auto const& g : variable_groups_)
            add_group(g);
        for (auto const& g : hom_variable_groups_)
            add_group(g);
        add_group(homogenizing_variables_);
        add_group(parameters_);
        return names;
    }


    void System::AddPathVariable(Var const& v)
    {
        ThrowIfSealed("AddPathVariable");
        // A homotopy's path variable must never share a name with a user variable
        // (else references to the name are ambiguous, and it corrupts hash-consing).
        // Auto-constructed homotopies avoid this via UniquePathVariableName; this is
        // the backstop for any caller (all homotopy builders funnel through here).
        if (v && VariableNameSet().count(v->name()))
            throw InvalidArgument("System::AddPathVariable: path-variable name \"" + v->name()
                + "\" collides with an existing system variable.  Choose a different name "
                  "(see UniquePathVariableName).");
        if (v && ParameterIndex(v) != parameters_.size())
            RefuseASecondRole("it is a parameter", v, "AddPathVariable");
        path_variable_ = v;
        InvalidateDifferentiation();
        have_path_variable_ = true;
    }



    bool System::HavePathVariable() const
    {
        return have_path_variable_;
    }












    /////////////////
    //
    // Variable ordering functions
    //
    ///////////////////

    VariableGroup System::VariableOrdering() const
    {
        bool have_homvars = NumHomVariables()>0;
        if (have_homvars && NumHomVariables() != NumVariableGroups())
            throw InvalidOperation("mismatch between number of homogenizing variables, and number of affine variables groups.  unable to form variable vector in FIFO ordering.  you probably need to homogenize the system.");



        VariableGroup constructed_ordering;

        unsigned affine_group_counter = 0, ungrouped_variable_counter = 0, hom_group_counter = 0;
        for (auto group_type : time_order_of_variable_groups_)
        {
            switch (group_type){
                case VariableGroupType::Affine:
                {
                    if (have_homvars)
                        constructed_ordering.push_back(homogenizing_variables_[affine_group_counter]);

                    constructed_ordering.insert(constructed_ordering.end(),
                                    variable_groups_[affine_group_counter].begin(),
                                    variable_groups_[affine_group_counter].end());
                    affine_group_counter++;
                    break;
                }
                case VariableGroupType::Homogeneous:
                {
                    constructed_ordering.insert(constructed_ordering.end(),
                                    hom_variable_groups_[hom_group_counter].begin(),
                                    hom_variable_groups_[hom_group_counter].end());
                    hom_group_counter++;
                    break;
                }
                case VariableGroupType::Ungrouped:
                {
                    constructed_ordering.push_back(ungrouped_variables_[ungrouped_variable_counter]);
                    ungrouped_variable_counter++;
                    break;
                }
                default:
                {
                    throw InternalError("unacceptable VariableGroupType in FIFOVariableOrdering");
                }
            }
        }

        #ifndef BERTINI_DISABLE_ASSERTS
        if (constructed_ordering.size()!=NumVariables()){
            std::stringstream err_msg;
            err_msg << "resulting constructed ordering has differing size (" << constructed_ordering.size() << ") from the number of variables in the problem (" << NumVariables() << ").";
            throw InternalError(err_msg.str());
        }

        #endif

        return constructed_ordering;
    }


    VariableGroup System::UserVariableOrdering() const
    {
        // the walk of DehomogenizePointFIFO: each group in the order it was added, an affine group
        // without its homogenizing variable
        VariableGroup ordering;
        unsigned affine_group_counter = 0, ungrouped_variable_counter = 0, hom_group_counter = 0;
        for (auto group_type : time_order_of_variable_groups_)
        {
            switch (group_type){
                case VariableGroupType::Affine:
                {
                    ordering.insert(ordering.end(), variable_groups_[affine_group_counter].begin(),
                                                    variable_groups_[affine_group_counter].end());
                    affine_group_counter++;
                    break;
                }
                case VariableGroupType::Homogeneous:
                {
                    ordering.insert(ordering.end(), hom_variable_groups_[hom_group_counter].begin(),
                                                    hom_variable_groups_[hom_group_counter].end());
                    hom_group_counter++;
                    break;
                }
                case VariableGroupType::Ungrouped:
                {
                    ordering.push_back(ungrouped_variables_[ungrouped_variable_counter]);
                    ungrouped_variable_counter++;
                    break;
                }
                default:
                    throw InternalError("unacceptable VariableGroupType in UserVariableOrdering");
            }
        }
        return ordering;
    }


    //private
    void System::ConstructOrdering() const
    {
        variable_ordering_ = VariableOrdering();
        have_ordering_ = true;
    }



    const VariableGroup& System::Variables() const
    {
        if (!have_ordering_){
            ConstructOrdering();
        }

        return variable_ordering_;
    }


    void System::CopyVariableStructure(System const& other)
    {
        ThrowIfSealed("CopyVariableStructure");
        this->ClearVariables();

        time_order_of_variable_groups_ = other.time_order_of_variable_groups_;

        this->ungrouped_variables_ = other.ungrouped_variables_;
        this->variable_groups_ = other.variable_groups_;
        hom_variable_groups_ = other.hom_variable_groups_;
        homogenizing_variables_ = other.homogenizing_variables_;

        path_variable_ = other.path_variable_;
        have_path_variable_ = other.have_path_variable_;

        variable_ordering_ = other.variable_ordering_;
        have_ordering_ = other.have_ordering_;
    }





    std::vector<unsigned> System::VariableGroupSizesFIFO() const
    {
        bool have_homvars = NumHomVariables()>0;
        if (have_homvars && NumHomVariables() != NumVariableGroups())
            throw InvalidOperation("mismatch between number of homogenizing variables, and number of affine variables groups.  unable to form variable vector in FIFO ordering.  you probably need to homogenize the system.");

        std::vector<unsigned> s;

        unsigned hom_group_counter(0), affine_group_counter(0);
        for (auto curr_grouptype : time_order_of_variable_groups_)
        {
            if (curr_grouptype==VariableGroupType::Homogeneous)
                s.push_back(static_cast<unsigned>(hom_variable_groups_[hom_group_counter++].size()));
            else if (curr_grouptype==VariableGroupType::Affine)
                s.push_back(static_cast<unsigned>(variable_groups_[affine_group_counter++].size() + (have_homvars ? 1 : 0)));
        }
        return s;
    }


    /////////////////
    //
    // Patching functions
    //
    ///////////////////



    void System::AutoPatchFIFO()
    {
        ThrowIfSealed("AutoPatch");
        if (!IsHomogeneous())
            throw InvalidOperation("requesting to AutoPatch a system which is not homogenized.  Homogenize it first.");

        patch_ = Patch(VariableGroupSizesFIFO());

        is_patched_ = true;
    }



    void System::CopyPatches(System const& other)
    {
        ThrowIfSealed("CopyPatches");
        if (!other.IsPatched())
            throw InvalidArgument("trying to copy patch from unpatched other system.  may only copy patch from a system which is already patched.");

        this->patch_ = other.patch_;
        is_patched_ = true;
    }






    /////////////////
    //
    // Functions involving the coefficients and degrees of functions in the systems.
    //
    ///////////////////

    template <typename NumT>
    typename Eigen::NumTraits<NumT>::Real System::CoefficientBound(unsigned num_evaluations) const
    {
        static_assert(Eigen::NumTraits<NumT>::IsComplex,"NumT must be a complex type");

        using RealT = typename Eigen::NumTraits<NumT>::Real;
        using ComplexT = NumT;

        RealT bound(0);

        // A system with no functions -- or no variables -- has no coefficient bound; same
        // convention as DegreeBound() below, which returns 0 for the same reason.  This is
        // not merely tidiness: either way f_vals and dh_dx below are EMPTY (dh_dx is
        // functions x variables), and Eigen's maxCoeff() on an empty array is UNDEFINED
        // BEHAVIOUR -- it asserts in a debug build and reads out of bounds in a release one.
        // `bertini.classic.input_file(bertini.System())` reached here (the CONFIG section emits
        // `coefficientbound:`) and segfaulted the interpreter.  See #395.
        if (NumTotalFunctions()==0 || NumVariables()==0)
            return bound;

        for (unsigned ii=0; ii < num_evaluations; ii++)
        {
            Vec<ComplexT> randy = RandomOfUnits<ComplexT>(static_cast<unsigned>(NumVariables()));

            if (!HavePathVariable())
            {
                Vec<ComplexT> f_vals = Eval(randy);
                Mat<ComplexT> dh_dx = Jacobian<ComplexT>();
                bound = max(f_vals.array().abs().maxCoeff(),
                             dh_dx.array().abs().maxCoeff(), bound);
                continue;
            }

            // A homotopy: at five real times from the start to the target, the largest kept.
            // Not at one random time of modulus one, where the denominator of a parameter's
            // path under a gamma, gamma*t + (1-t), can be near zero.
            for (int quarters = 4; quarters >= 0; --quarters)
            {
                ComplexT const time(RealT(quarters) / RealT(4));
                Vec<ComplexT> f_vals = Eval(randy, time);
                Mat<ComplexT> dh_dx = Jacobian<ComplexT>();
                bound = max(f_vals.array().abs().maxCoeff(),
                             dh_dx.array().abs().maxCoeff(), bound);
            }
        }
        return bound;
    }

    template double System::CoefficientBound<complex_dbl>(unsigned) const;
    template real_mp System::CoefficientBound<complex_mp>(unsigned) const;

    int System::DegreeBound() const
    {
        auto degs = Degrees(Variables());
        if (degs.empty())
            return 0;   // a system with no functions has no degree bound

        // A function that is not a polynomial reports degree -1.  That is an honest answer to
        // "what is your degree" and a catastrophic operand.  Taking a maximum hides it behind
        // any function of positive degree, and where it survives it poisons the arithmetic
        // downstream: the adaptive-precision bounds Phi = D(D-1)B and Psi = D*B come out
        // plausible-looking and negative respectively, so tracking fails obscurely instead of
        // refusing clearly.  A degree bound exists in order to be multiplied, so a system that
        // has none must not be handed a number.  See issue #439.
        if (std::any_of(degs.begin(), degs.end(), [](int d){ return d < 0; }))
            throw UnsuitableSystem("DegreeBound: this system has at least one function that is "
                "not a polynomial, so it has no degree bound.  Adaptive precision is the usual "
                "caller; track at fixed precision instead, or set the AMP bounds Phi and Psi "
                "yourself.");

        return *std::max_element(degs.begin(), degs.end());
    }


    std::vector<int> System::Degrees() const
    {
        // Degrees are in the variables: a parameter is a coefficient.  The count below takes every
        // symbol a function mentions, so a system with parameters is asked about its variables.
        if (!parameters_.empty())
            return Degrees(Variables());

        std::vector<int> degs;
        for (auto const& b : BlocksOfTheWholeSystem())
        {
            auto d = std::visit([](auto const& blk){ return blk.Degrees(); }, b);
            degs.insert(degs.end(), d.begin(), d.end());
        }
        return degs;
    }


    std::vector<int> System::Degrees(VariableGroup const& vars) const
    {
        std::vector<int> degs;
        for (auto const& b : BlocksOfTheWholeSystem())
        {
            auto d = std::visit([&](auto const& blk){ return blk.Degrees(vars); }, b);
            degs.insert(degs.end(), d.begin(), d.end());
        }
        return degs;
    }


    //
    //  ExpandToFunctionTree -- build the pure function-tree twin of a block-composed system.
    //  A verification / interop oracle (see the header).  Scoped to the current block types.
    //
    namespace {

        // Build the function-tree node for a single linear form  sum_c M(r,c)*var_c (+ M(r,n)),
        // where row r of M holds the coefficients and `vars` are the ordered variable nodes
        // (column c <-> vars[c]).  When `augmented`, the last column is the constant / augmenting
        // term; a homogenized block has no such column (its old constant is now a variable
        // coefficient).  Zero coefficients are skipped to keep the tree compact (and exact: a
        // skipped term is +0).
        Nd LinearFormNode(Mat<complex_mp> const& M, Eigen::Index r,
                          VariableGroup const& vars, size_t num_vars, bool augmented)
        {
            Nd form = augmented ? Nd(node::Complex::Make(M(r, static_cast<Eigen::Index>(num_vars)))) : nullptr;
            for (size_t c = 0; c < num_vars; ++c)
            {
                complex_mp const& coeff = M(r, static_cast<Eigen::Index>(c));
                if (coeff.real() == 0 && coeff.imag() == 0)
                    continue;
                Nd term = node::Complex::Make(coeff) * vars[c];
                form = form ? (form + term) : term;
            }
            return form ? form : Nd(node::Integer::Make(0));
        }

    } // anonymous namespace


    std::vector<Nd> System::NaturalFunctionsInUserCoordinates() const
    {
        if (homogenizing_variables_.empty())
            return NaturalFunctionsAsNodes();

        if (pre_homogenization_functions_.size() != NumNaturalFunctions())
            throw InvalidOperation("this system has " + std::to_string(NumNaturalFunctions())
                + " functions, but had " + std::to_string(pre_homogenization_functions_.size())
                + " when it was homogenized: whether the functions added since are written in the"
                " user's coordinates or with the homogenizing variables cannot be told, so the"
                " system has no known form in user coordinates.  Add every function before"
                " homogenizing.");

        // A slice's rows are not among the remembered functions, since its value changes: they
        // are written here, from the value it has now, over the user's variables.
        auto functions = pre_homogenization_functions_;
        size_t row = 0;
        for (auto const& block : blocks_)
        {
            auto const* linear = std::get_if<blocks::LinearFormsBlock>(&block);
            auto const num_rows = std::visit([](auto const& b){ return b.NumFunctions(); }, block);
            if (linear && linear->IsParameter())
            {
                auto const user_variables = VariablesOfASlice();
                auto const M = SliceCoefficientsInUserCoordinates(*linear);
                for (Eigen::Index r = 0; r < M.rows(); ++r)
                    functions[row + static_cast<size_t>(r)] =
                        LinearFormNode(M, r, user_variables, user_variables.size(), /*augmented=*/true);
            }
            row += num_rows;
        }
        return functions;
    }


    std::vector<Nd> System::FunctionsRememberedBeforeHomogenizing() const
    {
        std::vector<Nd> remembered;
        for (auto const& block : blocks_)
        {
            auto const* linear = std::get_if<blocks::LinearFormsBlock>(&block);
            if (linear && linear->IsParameter())
                remembered.insert(remembered.end(), linear->NumFunctions(), Nd(node::Integer::Make(0)));
            else
                AppendBlockAsNodes(block, remembered);
        }
        return remembered;
    }


    std::vector<Nd> System::NaturalFunctionsAsNodes() const
    {
        std::vector<Nd> out;
        for (auto const& blk : blocks_)
            AppendBlockAsNodes(blk, out);
        return out;
    }


    void System::AppendBlockAsNodes(Block const& blk, std::vector<Nd>& out) const
    {
        using namespace bertini::node;

        auto const& vars = Variables(); // ordered variable nodes; block column c <-> vars[c]

        {
            std::visit([&](auto const& b)
            {
                using B = std::decay_t<decltype(b)>;

                if constexpr (std::is_same_v<B, blocks::PolynomialBlock>)
                {
                    // already function-tree: each stored function is the bare expression node.
                    for (auto const& f : b.Functions())
                        out.push_back(f);
                }
                else if constexpr (std::is_same_v<B, blocks::ProductsOfLinearsBlock>)
                {
                    // f_i = prod_r ( row r of factor-matrix i . [vars ; 1] ), or . [vars] once the
                    // block is homogenized (the constant column has become a variable column)
                    const size_t n = b.NumVariables();
                    if (static_cast<size_t>(vars.size()) != n)
                        throw InternalError("ExpandToFunctionTree: products-of-linears variable count mismatch");
                    const bool augmented = !b.IsHomogenized();
                    for (auto const& M : b.Factors())
                    {
                        Nd prod = nullptr;
                        for (Eigen::Index r = 0; r < M.rows(); ++r)
                        {
                            Nd factor = LinearFormNode(M, r, vars, n, augmented);
                            prod = prod ? (prod * factor) : factor;
                        }
                        out.push_back(prod ? prod : Nd(Integer::Make(1))); // empty product == 1
                    }
                }
                else if constexpr (std::is_same_v<B, blocks::BlendBlock<System>>)
                {
                    // H = sum_i c_i(t) * operand_i, each operand expanded to nodes (recursion).
                    auto const& coeffs   = b.Coefficients();
                    auto const& operands = b.Operands();
                    const size_t k = b.NumFunctions();
                    std::vector<Nd> blended(k, nullptr);
                    for (size_t i = 0; i < operands.size(); ++i)
                    {
                        std::vector<Nd> fi = operands[i]->NaturalFunctionsAsNodes();
                        if (fi.size() < k)
                            throw InternalError("ExpandToFunctionTree: blend operand has too few functions");
                        for (size_t j = 0; j < k; ++j)
                        {
                            Nd term = coeffs[i] * fi[j];
                            blended[j] = blended[j] ? (blended[j] + term) : term;
                        }
                    }
                    for (auto& f : blended)
                        out.push_back(f ? f : Nd(Integer::Make(0)));
                }
                else if constexpr (std::is_same_v<B, blocks::RandomizationBlock<System>>)
                {
                    // g_i = sum_j c_ij * f_j * prod_g h_g^{(D_{i,g} - d_{j,g})}, the operand functions
                    // expanded recursively and the homogenizing-variable powers folded back in (so the
                    // expansion matches the block's homogenized evaluation).
                    std::vector<Nd> fj = b.Operand()->NaturalFunctionsAsNodes();      // N nodes
                    auto const& R   = b.RandomizationMatrix();                        // n x N
                    auto const& tgt = b.TargetMultidegrees();
                    auto const& omd = b.OperandMultidegrees();
                    auto const& homvars = b.HomVars();
                    const bool hom = b.IsHomogenized();
                    const size_t n = b.NumFunctions();
                    const size_t N = fj.size();
                    for (size_t i = 0; i < n; ++i)
                    {
                        Nd gi = nullptr;
                        for (size_t j = 0; j < N; ++j)
                        {
                            complex_mp const& c = R(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
                            if (c.real() == 0 && c.imag() == 0)
                                continue;
                            Nd term = Complex::Make(c) * fj[j];
                            if (hom)
                                for (size_t g = 0; g < homvars.size(); ++g)
                                {
                                    const int e = tgt[i][g] - omd[j][g];
                                    if (e > 0)
                                        term = term * pow(homvars[g], e);
                                }
                            gi = gi ? (gi + term) : term;
                        }
                        out.push_back(gi ? gi : Nd(Integer::Make(0)));
                    }
                }
                else if constexpr (std::is_same_v<B, blocks::LinearFormsBlock>)
                {
                    // each row is one affine linear form  sum_c M(r,c)*vars[c] (+ constant).  Affine:
                    // the trailing column is the constant.  Homogeneous (post-Homogenize): every column
                    // is a variable column (the old constant is now the homogenizing-variable coeff).
                    auto const& M = b.Coefficients();
                    const size_t n = b.NumVariables();
                    if (static_cast<size_t>(vars.size()) != n)
                        throw InternalError("ExpandToFunctionTree: linear-forms variable count mismatch");
                    for (Eigen::Index r = 0; r < M.rows(); ++r)
                    {
                        if (b.IsHomogenized())
                        {
                            Nd form = nullptr;
                            for (size_t c = 0; c < n; ++c)
                            {
                                complex_mp const& coeff = M(r, static_cast<Eigen::Index>(c));
                                if (coeff.real() == 0 && coeff.imag() == 0)
                                    continue;
                                Nd term = node::Complex::Make(coeff) * vars[c];
                                form = form ? (form + term) : term;
                            }
                            out.push_back(form ? form : Nd(Integer::Make(0)));
                        }
                        else
                        {
                            out.push_back(LinearFormNode(M, r, vars, n, true));   // augmented: last col is the constant
                        }
                    }
                }
                else if constexpr (std::is_same_v<B, blocks::MovingLinearFormsBlock>)
                {
                    // a held row is its linear form; a moving one is the blend of its start and target
                    auto const& at_start = b.StartCoefficients();
                    auto const& at_target = b.TargetCoefficients();
                    const size_t n = b.NumVariables();
                    if (static_cast<size_t>(vars.size()) != n)
                        throw InternalError("ExpandToFunctionTree: moving-linear-forms variable count mismatch");
                    if (!have_path_variable_)
                        throw InternalError("ExpandToFunctionTree: a moving slice in a system with no path variable");
                    const bool augmented = !b.IsHomogenized();
                    Nd const start_weight = b.HasGamma() ? Nd(Complex::Make(b.Gamma())) * b.StartWeight() : b.StartWeight();
                    Nd const target_weight = b.TargetWeight();
                    for (Eigen::Index r = 0; r < at_start.rows(); ++r)
                    {
                        Nd const start_form = LinearFormNode(at_start, r, vars, n, augmented);
                        if (b.IsHeld(static_cast<size_t>(r)))
                        {
                            out.push_back(start_form);
                            continue;
                        }
                        Nd const target_form = LinearFormNode(at_target, r, vars, n, augmented);
                        out.push_back(start_weight * start_form + target_weight * target_form);
                    }
                }
                else // any future block
                {
                    throw NotSupported("ExpandToFunctionTree: block type not yet supported");
                }
            }, blk);
        }
    }


    std::vector<Slice> System::LinearFormsAsSlices() const
    {
        // Recover one Slice per LinearFormsBlock.  The block's columns are indexed by the system's
        // variable ordering (see System::AddSlice), so the slice is rebuilt over Variables().
        std::vector<Slice> out;
        auto const& vars = Variables();

        for (auto const& blk : blocks_)
        {
            auto* p = std::get_if<blocks::LinearFormsBlock>(&blk);
            if (!p)
                continue;

            auto const& M = p->Coefficients();
            if (!p->IsHomogenized())
            {
                // affine: M is already augmented (trailing column is each form's constant).
                out.push_back(Slice::FromCoefficients(vars, M, /*homogeneous=*/false));
            }
            else
            {
                // homogenized: M has one column per variable and no separate constant column.
                // Re-augment with a zero constant so the recovered (homogeneous) slice evaluates
                // identically (the old constant already rides on the homogenizing variable's column).
                Mat<complex_mp> aug(M.rows(), M.cols() + 1);
                aug.leftCols(M.cols()) = M;
                aug.col(M.cols()).setZero();
                out.push_back(Slice::FromCoefficients(vars, aug, /*homogeneous=*/true));
            }
        }
        return out;
    }


    System System::ExpandToFunctionTree() const
    {
        // expand THIS system's blocks to nodes first (reads the current block structure)...
        std::vector<Nd> nodes = NaturalFunctionsAsNodes();

        // ...then build the twin from a copy (same variables / groups / hom vars / path variable /
        // patch / ordering), with all blocks replaced by one PolynomialBlock of those nodes.
        System result = *this;
        result.ClearBlocks();
        for (auto const& f : nodes)
            result.AddFunction(f);
        result.InvalidateDifferentiation();
        return result;
    }


    //
    //  Randomize -- square up an overdetermined system (see the header).  Construction (degrees,
    //  sorting, the coefficient matrix) happens here, on a copy, where System is complete; the
    //  RandomizationBlock just stores the finished matrix and multidegrees and evaluates.
    //
    namespace {

        // operand->Degrees(group_g)[j] gathered into operand_multidegrees[j][g].
        std::vector<std::vector<int>> OperandMultidegrees(System const& operand)
        {
            auto groups = operand.VariableGroups();
            const size_t G = groups.size();
            const size_t N = operand.NumNaturalFunctions();
            std::vector<std::vector<int>> md(N, std::vector<int>(G, 0));
            for (size_t g = 0; g < G; ++g)
            {
                auto dg = operand.Degrees(groups[g]);            // length N: degree of each function in group g
                for (size_t j = 0; j < N && j < dg.size(); ++j)
                    md[j][g] = dg[j];
            }
            return md;
        }

    } // anonymous namespace


    System System::AssembleRandomized(std::shared_ptr<System> operand, Mat<complex_mp> coefficients) const
    {
        const size_t G = operand->NumVariableGroups();
        const size_t N = operand->NumNaturalFunctions();
        const size_t n = static_cast<size_t>(coefficients.rows());

        if (static_cast<size_t>(coefficients.cols()) != N)
            throw InternalError("Randomize: coefficient matrix column count must equal the number of natural functions.");

        // Squaring up compensates degree differences by multiplying each combined function by a
        // power of the homogenizing variable, and that power is a difference of degrees.  A
        // function that is not a polynomial reports degree -1, and the target below, starting at
        // zero, used to launder it into a claim that the row has degree zero -- after which the
        // deficit came out as exactly one, so a transcendental function was quietly multiplied by
        // one power of a homogenizing variable for no reason.  Whether randomization means
        // anything at all for an analytic system is an open question (issue #440); until it is
        // answered, refuse rather than compute something indefensible.
        if (!operand->IsPolynomial())
            throw UnsuitableSystem("Randomize: this system has at least one function that is not "
                "a polynomial.  Squaring up combines functions and compensates their differing "
                "degrees, and a function without a degree has nothing to compensate, so the result "
                "would not mean what randomization is supposed to mean.");

        auto operand_md = OperandMultidegrees(*operand);

        // Row i's target multidegree is, per group, the largest degree among the functions actually
        // combined into it (those with a nonzero coefficient).  This makes every h-power deficit
        // D_{i,g} - d_{j,g} >= 0, and -- with the descending sort the auto path uses -- equal to the
        // row's own leading-function degree, so the path count is minimal.
        std::vector<std::vector<int>> target_md(n, std::vector<int>(G, 0));
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < N; ++j)
            {
                complex_mp const& c = coefficients(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
                if (c.real() == 0 && c.imag() == 0)
                    continue;
                for (size_t g = 0; g < G; ++g)
                    target_md[i][g] = std::max(target_md[i][g], operand_md[j][g]);
            }

        blocks::RandomizationBlock<System> block(operand, std::move(coefficients),
                                                 std::move(target_md), std::move(operand_md), G);

        System result = *this;          // share variables / groups / path variable / ordering
        result.ClearBlocks();           // drop this system's own functions...
        result.AddBlock(std::move(block));  // ...the randomized rows come from the block
        result.InvalidateDifferentiation();
        return result;
    }


    Mat<complex_mp> System::BuildRandomizationMatrix(std::shared_ptr<System> operand, std::size_t codimension) const
    {
        const size_t G = operand->NumVariableGroups();
        const size_t N = operand->NumNaturalFunctions();
        const size_t k = codimension;

        // Drawn at the ceiling of adaptive precision, like a patch, a slice and gamma, so the system
        // Randomize returns does not depend on the default precision in force when it is called
        // (#673): the matrix is the master the block's working copies are rounded from.
        const ScopedDefaultPrecision at_max_precision(MaxPrecisionAllowed());

        Mat<complex_mp> R(static_cast<Eigen::Index>(k), static_cast<Eigen::Index>(N));

        if (G == 1)
        {
            // single affine group: sort the operand's functions by descending degree, then R = [I | C].
            // The identity block makes g_i carry f_i with coefficient 1 (degree d_i); the random tail
            // C folds the lower-degree functions in, padded by hom-var powers.  deg g_i = d_i, so the
            // total-degree path count is the product of the k largest degrees -- optimal.
            //
            // Only the C tail is random, and it is drawn conjugate-orthonormal (ADR-0041) -- matching
            // Bertini 1, which builds every random complex matrix unitary.  C being dense leaves the
            // degree-optimal structure intact: after the descending sort every tail function is lower
            // degree than row i's leading f_i, so target_md[i] stays d_i regardless of C's nonzeros.
            operand->ReorderFunctionsByDegreeDecreasing();
            R.leftCols(static_cast<Eigen::Index>(k)).setIdentity();
            if (N > k)
                R.rightCols(static_cast<Eigen::Index>(N - k)) =
                    bertini::RandomConjugateOrthonormalMatrix<complex_mp>(
                        static_cast<unsigned>(k), static_cast<unsigned>(N - k));
        }
        else
        {
            // several variable groups: multidegrees are only partially ordered, so use a dense random
            // R with a common (componentwise-max) target multidegree -- correct, and optimal when the
            // functions share a multidegree.  Drawn conjugate-orthonormal (ADR-0041), like b1.
            R = bertini::RandomConjugateOrthonormalMatrix<complex_mp>(
                static_cast<unsigned>(k), static_cast<unsigned>(N));
        }

        return R;
    }


    System System::Randomize() const
    {
        const size_t N = NumNaturalFunctions();
        const size_t n = NumVariables() - NumHomVariableGroups();

        if (N < n)
            throw UnsuitableSystem("Randomize: system is underdetermined (fewer functions than variables), so it has no isolated solutions to capture.");

        auto operand = std::make_shared<System>(*this);
        Mat<complex_mp> R = BuildRandomizationMatrix(operand, n);
        return AssembleRandomized(operand, std::move(R));
    }


    System System::Randomize(int codimension) const
    {
        const size_t N = NumNaturalFunctions();

        if (codimension < 1)
            throw InvalidArgument("Randomize: codimension must be a positive number of functions.");
        if (static_cast<size_t>(codimension) >= N)
            throw InvalidArgument("Randomize: cannot randomize to the same or more functions than the system has; codimension must be less than the number of natural functions.");

        auto operand = std::make_shared<System>(*this);
        Mat<complex_mp> R = BuildRandomizationMatrix(operand, static_cast<size_t>(codimension));
        return AssembleRandomized(operand, std::move(R));
    }


    System System::Randomize(Mat<complex_mp> const& R) const
    {
        if (static_cast<size_t>(R.cols()) != NumNaturalFunctions())
            throw InvalidArgument("Randomize: supplied matrix must have one column per natural function of the system.");
        auto operand = std::make_shared<System>(*this);  // functions kept in their current order
        return AssembleRandomized(operand, R);
    }


    Mat<complex_mp> System::RandomizationMatrix() const
    {
        for (auto const& b : blocks_)
            if (auto const* rb = std::get_if<blocks::RandomizationBlock<System>>(&b))
                return rb->RandomizationMatrix();
        throw InvalidOperation("RandomizationMatrix: this system has no randomization block (it was not produced by Randomize()).");
    }


    void System::ReorderFunctionsByDegreeDecreasing()
    {
        ThrowIfSealed("ReorderFunctionsByDegreeDecreasing");
        auto degs = Degrees(Variables());

        // now we sort a vector of the indexing numbers by the degrees contained in degs.
        std::vector<size_t> indices(degs.size());
        //http://en.cppreference.com/w/cpp/algorithm/iota
        //http://www.cplusplus.com/doc/tutorial/typecasting/
        std::iota(begin(indices), end(indices), static_cast<size_t>(0));
        std::sort( begin(indices), end(indices), [&](size_t a, size_t b) { return degs[a] > degs[b]; } );



        // finally, we re-order the functions based on the indices we just computed
        std::vector<std::shared_ptr<node::Node> > re_ordered_functions(degs.size());
        size_t ind = 0;
        for (auto iter : indices)
        {
            re_ordered_functions[ind] = PolyBlock().Functions()[iter];
            ind++;
        }

        swap(PolyBlock().Functions(), re_ordered_functions);
        InvalidateDifferentiation();
    }



    void System::ReorderFunctionsByDegreeIncreasing()
    {
        ThrowIfSealed("ReorderFunctionsByDegreeIncreasing");
        auto degs = Degrees(Variables());

        // now we sort a vector of the indexing numbers by the degrees contained in degs.
        std::vector<size_t> indices(degs.size());
        //http://en.cppreference.com/w/cpp/algorithm/iota
        //http://www.cplusplus.com/doc/tutorial/typecasting/
        std::iota(begin(indices), end(indices), static_cast<size_t>(0));
        std::sort( begin(indices), end(indices), [&](size_t a, size_t b) { return degs[a] < degs[b]; } );



        // finally, we re-order the functions based on the indices we just computed
        std::vector<std::shared_ptr<node::Node> > re_ordered_functions(degs.size());
        size_t ind = 0;
        for (auto iter : indices)
        {
            re_ordered_functions[ind] = PolyBlock().Functions()[iter];
            ind++;
        }

        swap(PolyBlock().Functions(), re_ordered_functions);
        InvalidateDifferentiation();
    }











    /////////////////
    //
    // Clearing functions
    //
    ///////////////////

    void System::ClearVariables()
    {
        ThrowIfSealed("ClearVariables");
        ungrouped_variables_.clear();
        variable_groups_.clear();
        hom_variable_groups_.clear();
        homogenizing_variables_.clear();

        path_variable_.reset();
        have_path_variable_ = false;

        InvalidateDifferentiation();
        have_ordering_ = false;
    }






    void System::SimplifyFunctions()
    {
        ThrowIfSealed("SimplifyFunctions");
        using bertini::Simplify;
        if (auto* p = PolyBlockPtr())
            p->SimplifyFunctions();

        InvalidateDifferentiation();
    }



    void System::SimplifyDerivatives() const
    {
        SyncPolyBlock();
        if (auto* p = PolyBlockPtr())
        {
            if (!p->IsDifferentiated()) p->Differentiate();
            p->SimplifyDerivatives();
        }
    }



    void System::Simplify()
    {
        ThrowIfSealed("Simplify");
        SimplifyFunctions();
        SimplifyDerivatives();
    }











    //////////////////
    //
    //  output operators
    //
    ////////////////////

    void System::Describe(std::ostream& out, bool verbose) const
    {
        // --- variables ---
        out << NumVariableGroups() << (NumVariableGroups() == 1 ? " variable group:\n" : " variable groups:\n");
        {
            auto counter = 0;
            for (const auto& grp : variable_groups_)
            {
                out << "  group " << counter++ << ": ";
                for (auto const& v : grp) out << *v << " ";
                out << "\n";
            }
        }
        if (!hom_variable_groups_.empty())
        {
            out << NumHomVariableGroups() << " projective variable groups:\n";
            auto counter = 0;
            for (const auto& grp : hom_variable_groups_)
            {
                out << "  group " << counter++ << ": ";
                for (auto const& v : grp) out << *v << " ";
                out << "\n";
            }
        }
        if (NumHomVariables() != 0)
        {
            out << "  homogenizing variables: ";
            for (const auto& v : homogenizing_variables_) out << *v << " ";
            out << "\n";
        }
        if (!ungrouped_variables_.empty())
        {
            out << "  ungrouped variables: ";
            for (const auto& v : ungrouped_variables_) out << *v << " ";
            out << "\n";
        }

        // --- functions, block by block ---
        out << "\n" << NumNaturalFunctions() << (NumNaturalFunctions() == 1 ? " function:\n" : " functions:\n");
        VariableGroup vars;
        try { vars = VariableOrdering(); } catch (...) { /* unordered/malformed: print without var names */ }
        size_t row = 0;
        for (auto const& blk : blocks_)
            std::visit([&](auto const& b){
                // a block that was given a name, or is a slice, says so above its rows
                using B = std::decay_t<decltype(b)>;
                if constexpr (!std::is_same_v<B, blocks::PolynomialBlock>)
                {
                    bool is_slice = false;
                    if constexpr (std::is_same_v<B, blocks::LinearFormsBlock>)
                        is_slice = b.IsParameter();
                    if (b.HasName() || is_slice)
                    {
                        out << "  ";
                        if (b.HasName())
                            out << b.Name() << ", ";
                        if (is_slice)
                            out << "a slice:\n";
                        else
                            out << "a " << B::kind << " block:\n";
                    }
                }
                b.Describe(out, row, vars, verbose);
            }, blk);

        // --- named subexpressions: the functions above print these by name; show each one's value
        // here.  They are not stored separately --- they are discovered (Find) in the function trees
        // they are embedded in (nested ones included).
        if (auto* p = PolyBlockPtr())
        {
            std::vector<std::shared_ptr<const node::Node>> roots(p->Functions().begin(), p->Functions().end());
            auto named = node::Find<node::NamedExpression>(roots);
            if (!named.empty())
            {
                out << "\n" << named.size() << (named.size() == 1 ? " named subexpression:\n" : " named subexpressions:\n");
                for (auto const& ne : named)
                    out << "  " << ne->name() << " = " << ne->EntryNode() << "\n";
            }
        }

        // --- parameters / constants (only when present) ---
        if (NumParameters())
        {
            out << "\n" << NumParameters() << (NumParameters() == 1 ? " parameter:\n" : " parameters:\n");
            for (size_t ii = 0; ii < parameters_.size(); ++ii)
            {
                out << "  " << parameters_[ii]->name();
                if (parameter_has_value_[ii])
                {
                    auto const parts = parameter_values_[ii].DisplayParts();
                    out << " = " << parts.first;
                    if (parts.second != "0")
                        out << " + (" << parts.second << ")*I";
                }
                else
                    out << " (no value)";
                out << "\n";
            }
        }
        if (NumConstants())
        {
            out << "\n" << NumConstants() << " constants:\n";
            for (const auto& c : PolyBlockPtr()->ConstantSubfunctions())
                out << "  " << c->name() << " = " << c->EntryNode() << "\n";
        }

        // --- path variable / patch (only the informative bits) ---
        if (path_variable_)
            out << "\npath variable: " << path_variable_->name() << "\n";
        if (IsPatched())
        {
            if (verbose)
                out << "\n" << patch_;
            else
                out << "\npatched (" << NumPatches() << (NumPatches() == 1 ? " patch)\n" : " patches)\n");
        }
    }


    std::ostream& operator<<(std::ostream& out, const bertini::System & s)
    {
        s.Describe(out, /*verbose=*/false);
        return out;
    }









    /////////////////
    //
    // Arithemetic operators
    //
    ///////////////////


    std::vector<Nd> System::PatchFunctionsAsNodes() const
    {
        std::vector<Nd> rows;
        if (!is_patched_)
            return rows;

        // Mirrors Patch::EvalInPlace exactly: walk the variable ordering once, a group at a time,
        // accumulating sum_jj c_jj*x_jj and subtracting the 1.  Same walk the symbolic Jacobian
        // makes to append the patch's (constant) rows.
        auto const& coeffs = patch_.Coefficients();
        auto const& sizes  = patch_.VariableGroupSizes();
        VariableGroup const& vars = Variables();

        unsigned counter = 0;
        for (size_t ii = 0; ii < sizes.size(); ++ii)
        {
            Nd row;
            for (unsigned jj = 0; jj < sizes[ii]; ++jj)
            {
                Nd term = Complex::Make(coeffs[ii](static_cast<Eigen::Index>(jj))) * vars[counter];
                row = row ? (row + term) : term;
                ++counter;
            }
            rows.push_back(row ? (row - Integer::Make(1))
                               : std::static_pointer_cast<node::Node>(Integer::Make(-1)));
        }
        return rows;
    }


    void CheckVariableStructuresMatch(System const& a, System const& b,
                                      std::string const& operation,
                                      std::string const& a_name, std::string const& b_name)
    {
        auto complain = [&](std::string const& what, size_t na, size_t nb)
        {
            std::stringstream ss;
            ss << operation << " needs systems with the same variable structure, but " << a_name
               << " has " << na << " " << what << " and " << b_name << " has " << nb << ".";
            if (what == "homogenizing variables" && (na==0) != (nb==0))
                ss << "  One of them is projective and the other is affine, so they describe"
                      " points differently and nothing later would notice; homogenize and patch"
                      " them together before combining them.";
            throw InvalidArgument(ss.str());
        };

        // homogenizing variables FIRST: a projective/affine mix also shows up as a difference in
        // the variables, and "one is projective and the other is affine" is the useful diagnosis
        if (a.NumHomVariables() != b.NumHomVariables())
            complain("homogenizing variables", a.NumHomVariables(), b.NumHomVariables());

        // THE VARIABLES, not how many of them there are.  Counts agree for (x, y) against
        // (y, x), and a blend of two such systems evaluates one of them with its coordinates
        // exchanged.  Variables are canonical by name and a loaded system re-interns its own
        // (ADR-0068), so comparing the objects is comparing the names.
        auto names = [](VariableGroup const& group)
        {
            std::string out;
            for (auto const& v : group)
            {
                if (!out.empty())
                    out += ", ";
                out += v ? v->name() : std::string("<no variable>");
            }
            return out;
        };
        auto describe = [&names](System const& s)
        {
            std::ostringstream ss;
            ss << "(" << names(s.VariableOrdering()) << ")";
            auto const affine = s.VariableGroups();
            auto const projective = s.HomVariableGroups();
            if (affine.size() + projective.size() > 1 || s.NumUngroupedVariables() > 0)
            {
                ss << ", grouped as";
                for (auto const& g : affine)
                    ss << " [" << names(g) << "]";
                for (auto const& g : projective)
                    ss << " projective [" << names(g) << "]";
                if (s.NumUngroupedVariables() > 0)
                    ss << " ungrouped [" << names(s.UngroupedVariables()) << "]";
            }
            return ss.str();
        };

        auto const order_a = a.VariableOrdering();
        auto const order_b = b.VariableOrdering();
        bool const same_order = order_a == order_b;
        bool const same_groups = a.VariableGroups() == b.VariableGroups()
                              && a.HomVariableGroups() == b.HomVariableGroups()
                              && a.UngroupedVariables() == b.UngroupedVariables()
                              && a.HomogenizingVariables() == b.HomogenizingVariables();
        if (!same_order || !same_groups)
        {
            std::stringstream ss;
            ss << operation << " needs systems over the same variables, in the same groups and"
                  " the same order, but " << a_name << " is over " << describe(a) << " and "
               << b_name << " is over " << describe(b) << ".";

            std::vector<std::string> sorted_a, sorted_b;
            for (auto const& v : order_a) sorted_a.push_back(v ? v->name() : std::string());
            for (auto const& v : order_b) sorted_b.push_back(v ? v->name() : std::string());
            bool const same_names_in_order = sorted_a == sorted_b;
            std::sort(sorted_a.begin(), sorted_a.end());
            std::sort(sorted_b.begin(), sorted_b.end());

            if (same_order)
                ss << "  The variables and their order agree; the grouping does not, and the"
                      " grouping decides how a system is homogenized and what its degrees are.";
            else if (same_names_in_order)
                ss << "  The names agree, but the variables are different objects: one of the"
                      " systems holds variables that were not made by the variable factory.";
            else if (sorted_a == sorted_b)
                ss << "  They are the same variables in a different order, so a point means"
                      " different things to the two systems.";
            else
                ss << "  They are over different variables.";
            throw InvalidArgument(ss.str());
        }

        // A patch chooses which representative of a projective point is meant, so two patched
        // systems carrying different patches are not describing the same points.  An unpatched
        // one adopts the other's, which is what operator+= has always done.
        if (a.IsPatched() && b.IsPatched() && a.GetPatch() != b.GetPatch())
            throw InvalidArgument(operation + " cannot combine two patched systems whose "
                "patches differ: a patch chooses which representative of a projective point is "
                "meant, so these are not describing the same points.  Give them a common patch "
                "(System::CopyPatches) before combining them.");
    }


    void AdoptVariableStructure(System& into, System const& from)
    {
        if (into.NumVariables() != 0)
            throw InvalidOperation("AdoptVariableStructure: the receiving system already declares"
                " variables, so there is a structure to compare and nothing to adopt.");

        // CopyVariableStructure brings the other's path variable along; a path variable the
        // receiver already has is its own and stays
        bool const had_path_variable = into.HavePathVariable();
        auto const own_path_variable = had_path_variable ? into.GetPathVariable() : nullptr;
        into.CopyVariableStructure(from);
        if (had_path_variable)
            into.AddPathVariable(own_path_variable);
    }

    namespace {
        /// A system that says nothing about variables takes the word of the one it is combined with.
        bool DeclaresNoVariables(System const& s)
        {
            return s.NumVariables() == 0;
        }

        /// A copy of `s` over the variable structure of `from`.
        System OverTheVariables(System s, System const& from)
        {
            AdoptVariableStructure(s, from);
            return s;
        }
    }


    System& System::operator+=(System const& rhs)
    {
        ThrowIfSealed("operator+= (append functions)");
        if (this->NumTotalFunctions()!=rhs.NumTotalFunctions())
            throw InvalidArgument("cannot add two Systems with differing numbers of functions");

        // a side that declares no variables takes the other's; two that do must agree
        if (DeclaresNoVariables(*this) && !DeclaresNoVariables(rhs))
            AdoptVariableStructure(*this, rhs);
        else if (!DeclaresNoVariables(rhs))
            CheckVariableStructuresMatch(*this, rhs, "System+=System", "the left system", "the right system");


        //
        //  deal with the patches
        //
        if (!this->IsPatched() && rhs.IsPatched())
            CopyPatches(rhs);

        // the functions about to be added bring the parameters they mention
        AdoptParametersFrom(rhs, "System+=System");

        // the condition (this->IsPatched() && !rhs.IsPatched()) is ok.  nothing to do.
        // the condition (!this->IsPatched() && !rhs.IsPatched()) is ok.  nothing to do.
        // two patched systems with DIFFERENT patches were refused above.

        // make NEW Function wrappers rather than calling SetRoot on the existing
        // ones: the existing Function nodes are shared_ptrs, SHARED with whatever
        // system this one was (shallowly) copied from.  mutating them in place
        // rewrites that system's functions too — e.g. forming the homotopy
        // (1-t)*target + gamma*t*start used to corrupt both the target and the
        // start system (observed 2026-06-06).
        if (!this->HasStructuredBlocks() && !rhs.HasStructuredBlocks())
        {
            auto& lhsf = PolyBlock().Functions();
            auto const& rhsf = rhs.PolyFunctions();
            for (size_t ii = 0; ii < lhsf.size(); ++ii)
                lhsf[ii] = rhsf[ii] + lhsf[ii];
        }
        else
        {
            // One (or both) operands evaluate via a STRUCTURED block (products-of-linears, blend, ...)
            // -- e.g. the linear-product TotalDegreeLinearProduct or MHom start systems.  Their functions do NOT
            // live in the PolynomialBlock, so the pure-poly path above read rhs.PolyFunctions()
            // (empty) out of bounds and SEGFAULTED.  Expand every block to function-tree nodes on both
            // sides, blend pairwise, and store the result as a single PolynomialBlock (a function-tree
            // system, which evaluates and tracks correctly).
            auto lhsf = this->NaturalFunctionsAsNodes();
            auto rhsf = rhs.NaturalFunctionsAsNodes();
            if (lhsf.size() != rhsf.size())
                throw InvalidArgument("System+=System: natural function counts differ after expanding structured blocks");
            for (size_t ii = 0; ii < lhsf.size(); ++ii)
                lhsf[ii] = rhsf[ii] + lhsf[ii];
            blocks_.clear();
            PolyBlock().Functions() = std::move(lhsf);
        }

        InvalidateDifferentiation();
        return *this;
    }

    const System operator+(System lhs, System const& rhs)
    {
        return lhs+=rhs;
    }


    System& System::operator*=(std::shared_ptr<node::Node> const& N)
    {
        ThrowIfSealed("operator*= (multiply functions)");
        // new wrappers, not SetRoot — see comment in operator+= above.
        if (!HasStructuredBlocks())
        {
            for (auto& f : PolyBlock().Functions())
                f = N * f;
        }
        else
        {
            // Structured-block system (e.g. linear-product TotalDegreeLinearProduct / MHom): its functions are NOT
            // in the PolynomialBlock, so multiplying only PolyBlock().Functions() would silently
            // no-op (a WRONG result -- e.g. gamma*t*TotalDegreeLinearProduct leaving the start system unscaled).
            // Expand every block to function-tree nodes, scale, and store as a pure PolynomialBlock.
            auto fns = NaturalFunctionsAsNodes();
            for (auto& f : fns)
                f = N * f;
            blocks_.clear();
            PolyBlock().Functions() = std::move(fns);
        }
        InvalidateDifferentiation();
        return *this;
    }


    const System operator*(System s, std::shared_ptr<node::Node> const&  N)
    {
        return s*=N;
    }


    const System operator*(std::shared_ptr<node::Node> const&  N, System const& s)
    {
        return s*N;
    }



    System Concatenate(System sys1, System const& sys2)
    {
        // First the variable structure: the same check every combining operation makes, on the
        // variables themselves.  A side that declares no variables takes the other's.
        if (DeclaresNoVariables(sys1) && !DeclaresNoVariables(sys2))
            AdoptVariableStructure(sys1, sys2);
        else if (!DeclaresNoVariables(sys2))
            CheckVariableStructuresMatch(sys1, sys2, "Concatenate",
                                         "the first system", "the second system");

        if (sys2.IsPatched() && !sys1.IsPatched())
            sys1.CopyPatches(sys2); // give the unpatched result sys2's patch

        // the functions about to be appended bring the parameters they mention
        sys1.AdoptParametersFrom(sys2, "Concatenate");
        // the other cases are automatically covered.  sys1 already patched, or neither patched.

        // Append sys2's functions to sys1, block by block.  We cannot just iterate
        // sys2.Function(ii): that reads only the PolynomialBlock (PolyBlockPtr()->Functions()),
        // so a system whose rows live in a structured block -- a linear-forms slice, a
        // products-of-linears block -- would be skipped (and null-deref if it has no polynomial
        // block at all).  Instead merge sys2's polynomial functions into sys1's PolynomialBlock
        // and copy each structured block verbatim (they are value-in and indexed by the shared
        // variable ordering, which we have already checked matches).
        for (auto const& blk : sys2.Blocks())
        {
            std::visit([&sys1](auto const& b) {
                using B = std::decay_t<decltype(b)>;
                if constexpr (std::is_same_v<B, blocks::PolynomialBlock>)
                {
                    for (auto const& f : b.Functions())
                        sys1.AddFunction(f);
                }
                else
                {
                    sys1.AddBlock(b);
                }
            }, blk);
        }

        return sys1;
    }


    System operator&(System const& top, System const& bottom)
    {
        return Concatenate(top, bottom);
    }


    namespace {
        /// `base` if no variable of the systems has it, else the first of `base_1`, `base_2`, ...
        /// that none has.
        std::string NameNoVariableOfTheseHas(std::initializer_list<System const*> systems, std::string const& base)
        {
            std::set<std::string> names;
            for (System const* s : systems)
            {
                auto const these = s->VariableNameSet();
                names.insert(these.begin(), these.end());
            }
            if (!names.count(base))
                return base;
            for (unsigned long k = 1; ; ++k)
            {
                std::string candidate = base + "_" + std::to_string(k);
                if (!names.count(candidate))
                    return candidate;
            }
        }

        /// A path variable is named by the caller or by the builder, and never with an empty name.
        void RefuseAnEmptyPathVariableName(std::string const& path_variable_name)
        {
            if (path_variable_name.empty())
                throw InvalidArgument("MakeStraightLineHomotopy: the path variable's name is empty.  "
                                      "Give it a name, or build the homotopy without one to have it named "
                                      "t, or t_1, t_2, ... when a variable has that name.");
        }
    }


    std::string UniquePathVariableName(System const& target, std::string base)
    {
        return NameNoVariableOfTheseHas({&target}, base);
    }


    System MakeStraightLineHomotopy(System const& target, System const& start, Gamma const& gamma)
    {
        return MakeStraightLineHomotopy(target, start, gamma,
                                        NameNoVariableOfTheseHas({&target, &start}, "t"));
    }


    System MakeStraightLineHomotopy(System const& target, System const& start, System const& fixed,
                                    Gamma const& gamma)
    {
        return MakeStraightLineHomotopy(target, start, fixed, gamma,
                                        NameNoVariableOfTheseHas({&target, &start, &fixed}, "t"));
    }


    namespace {
        /// The gamma a straight-line homotopy multiplies its start by, as a node; null for no
        /// gamma at all.  A random one is drawn here, when this is called.
        std::shared_ptr<node::Node> GammaAsANode(Gamma const& gamma)
        {
            if (gamma.IsNone())
                return nullptr;
            if (gamma.IsStated())
                return gamma.StatedValue().AsNode();
            // gamma trick: norm-1 complex at max precision (a Complex node caps at its creation
            // precision, so generate the constant at the AMP ceiling -- like patch coefficients --
            // rather than the current default)
            ScopedThreadPrecision const at_the_ceiling(MaxPrecisionAllowed());
            return node::Complex::Make(RandomUnit<complex_mp>());
        }
    }


    System MakeStraightLineHomotopy(System const& target, System const& start, Gamma const& gamma,
                                    std::string const& path_variable_name)
    {
        RefuseAnEmptyPathVariableName(path_variable_name);

        // an end that declares no variables is over the other end's
        if (DeclaresNoVariables(target) != DeclaresNoVariables(start))
            return DeclaresNoVariables(target)
                ? MakeStraightLineHomotopy(OverTheVariables(target, start), start, gamma, path_variable_name)
                : MakeStraightLineHomotopy(target, OverTheVariables(start, target), gamma, path_variable_name);

        // The a start and a target of a homotopy must describe points the same way, or the deformation runs
        // between things that do not correspond -- and nothing downstream notices, because the
        // shapes still agree and the tracking still runs.  Same check System+=System makes.
        CheckVariableStructuresMatch(target, start, "MakeStraightLineHomotopy",
                                     "the target system", "the start system");

        auto t = node::Variable::Make(path_variable_name);
        auto const g = GammaAsANode(gamma);   // null: no gamma anywhere in the arithmetic
        std::shared_ptr<node::Node> const start_coefficient = g ? g * t : std::static_pointer_cast<node::Node>(t);

        System homotopy;
        if (start.HasStructuredBlocks() || target.HasStructuredBlocks())
        {
            // A block-backed system (e.g. a products-of-linears start, or a randomized target)
            // cannot be fused into a node-arithmetic homotopy: operator+ / operator* only combine
            // the PolynomialBlock functions and silently ignore structured blocks.  So whenever
            // EITHER side carries a structured block, combine the two systems with a blend block:
            // H = (1-t)*target + gamma*t*start, evaluated by blending whole Systems.  The homotopy
            // carries target's variable structure and patch; the blend contributes the natural
            // rows.  ClearBlocks drops the shell's own function blocks (a structured target's rows
            // live in a structured block, not a PolynomialBlock, so ClearFunctions would leave them
            // to be evaluated a second time alongside the blend).  This is how ZeroDimSolver forms its homotopy.
            homotopy = target;
            homotopy.ClearBlocks();
            homotopy.AddPathVariable(t);
            std::vector<std::shared_ptr<node::Node>> coeffs{ 1 - t, start_coefficient };
            std::vector<std::shared_ptr<const System>> operands{
                std::make_shared<System>(target),
                std::make_shared<System>(start) };
            homotopy.AddBlock(blocks::BlendBlock<System>(t, std::move(coeffs), std::move(operands)));
        }
        else
        {
            homotopy = (1-t)*target + start_coefficient*start;
            homotopy.AddPathVariable(t);
        }
        // The homotopy is what the TRACKER measures, so the target's auxiliary coordinates have
        // to travel with it or truncation during tracking would judge coordinates the author
        // excluded (b2#403).  Node arithmetic builds a fresh System and carries none of them, so
        // set them here for both branches rather than relying on the copy in the structured one.
        homotopy.SetAuxiliaryVariableGroups(target.AuxiliaryVariableGroups());
        homotopy.SetAuxiliaryCoordinates(target.AuxiliaryCoordinates());
        return homotopy;
    }


    System MakeStraightLineHomotopy(System const& target, System const& start, System const& fixed,
                                    Gamma const& gamma, std::string const& path_variable_name)
    {
        RefuseAnEmptyPathVariableName(path_variable_name);

        // the rows that deform, by what they are at each end of the path
        System const& start_moving = start;
        System const& end_moving = target;

        if (start_moving.NumNaturalFunctions() != end_moving.NumNaturalFunctions())
            throw InvalidArgument("MakeStraightLineHomotopy: the start and the target must have the same number of functions (they are the start and target of the rows that deform).");

        // an operand that declares no variables is over the variables of the first one that does
        {
            System const* declared = nullptr;
            for (System const* s : {&fixed, &start_moving, &end_moving})
                if (!declared && !DeclaresNoVariables(*s))
                    declared = s;
            bool const some_undeclared = DeclaresNoVariables(fixed)
                                      || DeclaresNoVariables(start_moving)
                                      || DeclaresNoVariables(end_moving);
            if (declared && some_undeclared)
            {
                auto over = [declared](System const& s)
                {
                    return DeclaresNoVariables(s) ? OverTheVariables(s, *declared) : System(s);
                };
                return MakeStraightLineHomotopy(over(end_moving), over(start_moving), over(fixed),
                                                gamma, path_variable_name);
            }
        }

        // Same variable structure across all three, including whether they are projective and
        // which patch they carry: a homotopy whose ends describe points differently deforms
        // between things that do not correspond, and nothing downstream notices.
        CheckVariableStructuresMatch(fixed, start_moving, "MakeStraightLineHomotopy",
                                     "the fixed system", "the start system");
        CheckVariableStructuresMatch(fixed, end_moving, "MakeStraightLineHomotopy",
                                     "the fixed system", "the target system");
        if (start_moving.HavePathVariable() || end_moving.HavePathVariable() || fixed.HavePathVariable())
            throw InvalidArgument("MakeStraightLineHomotopy: the fixed, start and target systems must not already have a path variable.");

        // Catch the equations being placed in the wrong block.  Compare top-level functions
        // structurally, expanding any structured block via NaturalFunctionsAsNodes so polynomial
        // and slice/products rows alike are covered.  Two failure modes:
        //   * a fixed equation also living in the moving rows -- the rows that move must be ONLY the
        //     moving rows, so a fixed function appearing there is a duplicate (the typical cause:
        //     concatenating the fixed system into start_moving/end_moving; see issue #258); and
        //   * a moving row identical at both endpoints -- it does not actually move and belongs in
        //     `fixed`.  The blend pairs the moving rows by position, so this check is positional.
        //
        // IDENTITY IS DECIDED ON THE CANONICAL ENCODING, NEVER ON operator<<.  The stream render is
        // PRESENTATION: the default ostream precision is 6 significant digits, so two genuinely
        // different rows that agree to 6 digits render identically and were falsely refused --
        // a valid homotopy rejected with a message asserting the two endpoints were the same
        // (issue #391; measured refusals at rows 1e-3 apart on a constant of 2409, and 1.6e-7 apart
        // on a constant of 0.163, so it is a ~1e-6 RELATIVE collision at every scale).  The
        // canonical encoding is the exact-value form the content digests are built on (ADR-0042),
        // which is precisely the preimage-not-presentation distinction that rule exists to enforce.
        // operator<< is still used for the human-readable message text, which is what it is for.
        auto function_keys = [](System const& s) {
            std::vector<std::string> out;
            for (auto const& f : s.NaturalFunctionsAsNodes())
                out.push_back(node::CanonicalEncoding(f));
            return out;
        };
        auto readable = [](auto const& f) {   // generic: whatever NaturalFunctionsAsNodes yields
            std::ostringstream ss;
            ss << f;
            return ss.str();
        };
        auto const fixed_nodes = fixed.NaturalFunctionsAsNodes();
        auto const start_nodes = start_moving.NaturalFunctionsAsNodes();
        auto const fixed_funcs = function_keys(fixed);
        auto const start_funcs = function_keys(start_moving);
        auto const end_funcs   = function_keys(end_moving);

        for (size_t i = 0; i < fixed_funcs.size(); ++i)
            if (std::find(start_funcs.begin(), start_funcs.end(), fixed_funcs[i]) != start_funcs.end()
             || std::find(end_funcs.begin(),   end_funcs.end(),   fixed_funcs[i]) != end_funcs.end())
                throw InvalidArgument(
                    "MakeStraightLineHomotopy: the function `" + readable(fixed_nodes[i]) + "` appears in both "
                    "the fixed system and the rows that deform.  The start and the target must contain ONLY "
                    "the rows that deform, not the fixed system as well -- did "
                    "you concatenate the fixed system into them?");

        for (size_t i = 0; i < start_funcs.size(); ++i)   // start/end agree in count (checked above)
            if (start_funcs[i] == end_funcs[i])
                throw InvalidArgument(
                    "MakeStraightLineHomotopy: row " + std::to_string(i) + " (`" + readable(start_nodes[i])
                    + "`) is identical in the start and the target, so it does not deform; put "
                    "equations that stay in `fixed` instead.");

        auto t = node::Variable::Make(path_variable_name);
        auto const g = GammaAsANode(gamma);   // null: no gamma anywhere in the arithmetic
        std::shared_ptr<node::Node> const start_coefficient = g ? g * t : std::static_pointer_cast<node::Node>(t);

        // Keep the fixed system's blocks as sibling blocks (do NOT clear them): they are autonomous,
        // so they are evaluated once per point and contribute nothing to dH/dt as the moving rows
        // slide.  Append a single blend block that moves only the moving rows:
        //   moving = (1-t)*end_moving + gamma*t*start_moving   (t=1 -> gamma*start, t=0 -> end).
        // As in the other overload's blend branch, but blending only the deforming operands instead of whole
        // systems, so the fixed equations are never duplicated or scaled.
        System homotopy = fixed;
        homotopy.AddPathVariable(t);
        std::vector<std::shared_ptr<node::Node>> coeffs{ 1 - t, start_coefficient };
        std::vector<std::shared_ptr<const System>> operands{
            std::make_shared<System>(end_moving),
            std::make_shared<System>(start_moving) };
        homotopy.AddBlock(blocks::BlendBlock<System>(t, std::move(coeffs), std::move(operands)));
        return homotopy;
    }


    System Clone(System const& sys)
    {
        // Memory-isolating clone (ADR-0027).  Since the evaluation path no longer
        // writes shared node state, per-thread copies may share the immutable node DAG
        // and the compiled SLP Program; each copy only needs its own evaluation Memory.  The System
        // copy constructor provides exactly that: it shares the node DAG (nodes are shared_ptr) and,
        // per block, shares the compiled Program while copying the per-thread SLPMemory; the
        // operand-holding blocks (BlendBlock, RandomizationBlock) deep-copy their nested operand
        // Systems the same way (own Memory, shared DAG).  No mutable state is shared, so a clone is
        // safe to evaluate concurrently with the original.
        //
        // This replaces the old text-archive serialize/deserialize round trip + re-Differentiate()
        // (issue #246): no deep copy of the DAG, and no SLP recompile (the clone reuses the source's
        // compiled Program).
        return System(sys);
    }


    void Simplify(System & sys)
    {
        sys.Simplify();
    }


    const System::Var& System::GetPathVariable() const
    {
        if (this->HavePathVariable())
            return this->path_variable_;
        throw InvalidOperation("trying to get path variable for a system which doesn't have a path variable defined");
    }


    System System::SubstitutePathVariable(Var const& new_path_variable, Nd const& path_variable_as) const
    {
        if (!HavePathVariable())
            throw InvalidOperation("SubstitutePathVariable: this system has no path variable to substitute.");
        if (!new_path_variable || !path_variable_as)
            throw InvalidArgument("SubstitutePathVariable: the new path variable and its expression must be given.");
        if (new_path_variable->name() == path_variable_->name())
            throw InvalidArgument("SubstitutePathVariable: the new path variable must have another name than the "
                                  "current one, \"" + path_variable_->name() + "\".");
        // t(w) may use w and nothing else: a system variable in it would change the functions of
        // the space variables, not only how time is measured
        for (auto const& v : node::GatherVariables(std::static_pointer_cast<const node::Node>(path_variable_as)))
            if (v->name() != new_path_variable->name())
                throw InvalidArgument("SubstitutePathVariable: the expression for the path variable may use only the "
                                      "new path variable \"" + new_path_variable->name() + "\", and it uses \""
                                      + v->name() + "\".");

        SubstitutionMap const substitution{{path_variable_->name(), path_variable_as}};

        System result(*this);   // an unsealed copy
        for (auto& block : result.blocks_)
            std::visit([&](auto& b)
            {
                using B = std::decay_t<decltype(b)>;
                if constexpr (std::is_same_v<B, blocks::PolynomialBlock>)
                {
                    for (auto& f : b.Functions())
                        f = f->Subs(substitution);
                    b.Invalidate();
                }
                else if constexpr (std::is_same_v<B, blocks::BlendBlock<System>>)
                    b = b.WithPathVariableSubstituted(new_path_variable, substitution);
                else if constexpr (std::is_same_v<B, blocks::RandomizationBlock<System>>)
                {
                    // a randomization evaluates its operand with no time, so one whose operand has
                    // a path variable cannot be evaluated, and substituting it would hide that
                    if (b.Operand()->HavePathVariable())
                        throw InvalidOperation("SubstitutePathVariable: this system randomizes a homotopy, "
                                               "and a randomization does not evaluate the path variable of what "
                                               "it randomizes.  Randomize the target before making the homotopy.");
                }
                else if constexpr (std::is_same_v<B, blocks::MovingLinearFormsBlock>)
                    b = b.WithPathVariableSubstituted(new_path_variable, substitution);
                // linear-forms and products-of-linears blocks have no path variable
            }, block);


        result.path_variable_.reset();
        result.have_path_variable_ = false;
        result.AddPathVariable(new_path_variable);   // refuses a name a system variable has
        return result;
    }


    // Explicit instantiation definitions — paired with extern template declarations in system.hpp.

    template void System::EvalInPlace<complex_dbl>(Vec<complex_dbl>&) const;
    template void System::EvalInPlace<complex_mp>(Vec<complex_mp>&) const;
    template void System::EvalInPlace<complex_iv_mp>(Vec<complex_iv_mp>&) const;
    template void System::EvalInPlace<complex_iv_dbl>(Vec<complex_iv_dbl>&) const;

    template Vec<complex_dbl> System::Eval<complex_dbl>() const;
    template Vec<complex_mp> System::Eval<complex_mp>() const;
    template Vec<complex_iv_mp> System::Eval<complex_iv_mp>() const;
    template Vec<complex_iv_dbl> System::Eval<complex_iv_dbl>() const;

    template void System::JacobianInPlace<complex_dbl>(Mat<complex_dbl>&) const;
    template void System::JacobianInPlace<complex_mp>(Mat<complex_mp>&) const;
    template void System::JacobianInPlace<complex_iv_mp>(Mat<complex_iv_mp>&) const;
    template void System::JacobianInPlace<complex_iv_dbl>(Mat<complex_iv_dbl>&) const;

    template Mat<complex_dbl> System::Jacobian<complex_dbl>() const;
    template Mat<complex_mp> System::Jacobian<complex_mp>() const;
    template Mat<complex_iv_mp> System::Jacobian<complex_iv_mp>() const;
    template Mat<complex_iv_dbl> System::Jacobian<complex_iv_dbl>() const;

    template Mat<complex_dbl> System::Jacobian<complex_dbl>(const Vec<complex_dbl>&) const;
    template Mat<complex_mp> System::Jacobian<complex_mp>(const Vec<complex_mp>&) const;
    template Mat<complex_iv_mp> System::Jacobian<complex_iv_mp>(const Vec<complex_iv_mp>&) const;
    template Mat<complex_iv_dbl> System::Jacobian<complex_iv_dbl>(const Vec<complex_iv_dbl>&) const;

    template void System::JacobianInPlace<complex_dbl>(Mat<complex_dbl>&, const Vec<complex_dbl>&) const;
    template void System::JacobianInPlace<complex_mp>(Mat<complex_mp>&, const Vec<complex_mp>&) const;
    template void System::JacobianInPlace<complex_iv_mp>(Mat<complex_iv_mp>&, const Vec<complex_iv_mp>&) const;
    template void System::JacobianInPlace<complex_iv_dbl>(Mat<complex_iv_dbl>&, const Vec<complex_iv_dbl>&) const;

    template void System::TimeDerivativeInPlace<complex_dbl>(Vec<complex_dbl>&) const;
    template void System::TimeDerivativeInPlace<complex_mp>(Vec<complex_mp>&) const;
    template void System::TimeDerivativeInPlace<complex_iv_mp>(Vec<complex_iv_mp>&) const;
    template void System::TimeDerivativeInPlace<complex_iv_dbl>(Vec<complex_iv_dbl>&) const;

    template Vec<complex_dbl> System::TimeDerivative<complex_dbl>() const;
    template Vec<complex_mp> System::TimeDerivative<complex_mp>() const;
    template Vec<complex_iv_mp> System::TimeDerivative<complex_iv_mp>() const;
    template Vec<complex_iv_dbl> System::TimeDerivative<complex_iv_dbl>() const;

    template void System::SetVariables<complex_dbl>(const Vec<complex_dbl>&) const;
    template void System::SetVariables<complex_mp>(const Vec<complex_mp>&) const;
    template void System::SetVariables<complex_iv_mp>(const Vec<complex_iv_mp>&) const;
    template void System::SetVariables<complex_iv_dbl>(const Vec<complex_iv_dbl>&) const;

    template void System::SetPathVariable<complex_dbl>(complex_dbl const&) const;
    template void System::SetPathVariable<complex_mp>(complex_mp const&) const;
    template void System::SetPathVariable<complex_iv_mp>(complex_iv_mp const&) const;
    template void System::SetPathVariable<complex_iv_dbl>(complex_iv_dbl const&) const;

    template void System::SetAndReset<complex_dbl>(Vec<complex_dbl> const&, complex_dbl const&) const;
    template void System::SetAndReset<complex_mp>(Vec<complex_mp> const&, complex_mp const&) const;
    template void System::SetAndReset<complex_iv_mp>(Vec<complex_iv_mp> const&, complex_iv_mp const&) const;
    template void System::SetAndReset<complex_iv_dbl>(Vec<complex_iv_dbl> const&, complex_iv_dbl const&) const;

    template void System::SetAndReset<complex_dbl>(Vec<complex_dbl> const&) const;
    template void System::SetAndReset<complex_mp>(Vec<complex_mp> const&) const;
    template void System::SetAndReset<complex_iv_mp>(Vec<complex_iv_mp> const&) const;
    template void System::SetAndReset<complex_iv_dbl>(Vec<complex_iv_dbl> const&) const;

}
