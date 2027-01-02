#include <boost/test/unit_test.hpp>
#include "bertini2/system/straight_line_program.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"
#include "bertini2/system/start_systems.hpp"

#include <set>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <cstdlib>
#include <chrono>
#include <cstdlib>
#include <atomic>
#include <gmp.h>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace slp_test_tests {

using Variable = bertini::node::Variable;

using bertini::Operation;
using SLP = bertini::StraightLineProgram;
template<typename NumT> using Vec = bertini::Vec<NumT>;
template<typename NumT> using Mat = bertini::Mat<NumT>;
using complex_dbl = bertini::complex_dbl;

BOOST_AUTO_TEST_SUITE(SLP_tests)


// set up some systems for testing
bertini::System SingleVariableTestSystem(){
    std::string str = "function f; variable_group x; f = x+1;";

    bertini::System sys;
    [[maybe_unused]] bool success = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    return sys;
}


bertini::System TwoVariableTestSystem(){
    std::string str = "function f,g; variable_group x,y; f = x^2+y^2-1; g = x-y;";

    bertini::System sys;
    [[maybe_unused]] bool success = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    return sys;
}



bertini::System ThreeVariableTestSystem(){
    std::string str = "function f, g, h; variable_group x, y, z; f = x+1; g = y-1; h =z/3;";


    bertini::System sys;
    [[maybe_unused]] bool success = bertini::parsing::classic::parse(str.begin(), str.end(), sys);

    return sys;
}




bertini::System HomotopyTotalDegreeTestSystem(){
    std::string str = "function f, g, h; variable_group x, y, z; f = x+1; g = y-1; h =z/3;";


    bertini::System sys;
    [[maybe_unused]] bool success = bertini::parsing::classic::parse(str.begin(), str.end(), sys);
    sys.Homogenize();
    sys.AutoPatch();


    using Var = std::shared_ptr<Variable>;

    Var t = Variable::Make("t");

    bertini::start_system::TotalDegreeBinomial start(sys);

    auto homotopy = (1-t)*sys + t*start;

    return homotopy;
}








// begin the actual tests


// super basic -- tests of arities
BOOST_AUTO_TEST_CASE(operation_arities)
{
    BOOST_CHECK(IsUnary(Operation::Negate));
    BOOST_CHECK(IsUnary(Operation::Assign));


    BOOST_CHECK(!IsUnary(Operation::Add));
    BOOST_CHECK(!IsUnary(Operation::Subtract));
    BOOST_CHECK(!IsUnary(Operation::Multiply));
    BOOST_CHECK(!IsUnary(Operation::Divide));
    BOOST_CHECK(!IsUnary(Operation::Power));
}






BOOST_AUTO_TEST_CASE(can_make_from_system)
{
    auto sys = SingleVariableTestSystem();

    auto slp = SLP(sys);
}


BOOST_AUTO_TEST_CASE(has_correct_size)
{
    auto sys = SingleVariableTestSystem();

    auto slp = SLP(sys);

    BOOST_CHECK_EQUAL(slp.NumFunctions(), sys.NumNaturalFunctions());
    BOOST_CHECK_EQUAL(slp.NumVariables(), sys.NumVariables());
}



BOOST_AUTO_TEST_CASE(evaluate_simple_system)
{
    auto sys = SingleVariableTestSystem();

    auto slp = SLP(sys);

    Vec<complex_dbl> values(1);

    values(0) = complex_dbl(2.0);


    slp.Eval(values);


    Vec<complex_dbl> f = slp.GetFuncVals<complex_dbl>();
    bertini::Mat<complex_dbl> J = slp.GetJacobian<complex_dbl>();

    // x = 2, and the function is f=x+1
    BOOST_CHECK_EQUAL(f(0), 3.);

    //the system is [f] = [x+1] = [1]

    // so J = matrix of partial derivatives
    //    J = [df/dx] = []

    BOOST_CHECK_EQUAL(J(0,0), 1.);
}


BOOST_AUTO_TEST_CASE(number_variables_system2)
{
    bertini::System sys = TwoVariableTestSystem();
    auto slp = SLP(sys);

    BOOST_CHECK_EQUAL(slp.NumVariables(), sys.NumVariables());

}


BOOST_AUTO_TEST_CASE(evaluate_system2)
{
    bertini::System sys = TwoVariableTestSystem();
    auto slp = SLP(sys);

    Vec<complex_dbl> values(2);

    values(0) = complex_dbl(0.5); // x = 0.5
    values(1) = complex_dbl(0.1); // y = 0.1




    slp.Eval(values);
    Vec<complex_dbl> f = slp.GetFuncVals<complex_dbl>();
    bertini::Mat<complex_dbl> J = slp.GetJacobian<complex_dbl>();


    // not returned yet -- point_d parVals, vec_d parDer,  mat_d Jp

    complex_dbl x{values(0)}, y{values(1)};

    BOOST_CHECK_SMALL(abs(f(0) - (pow(x,2)+pow(y,2)-1.)),1e-15); // x^2+y^2-1
    BOOST_CHECK_SMALL(abs(f(1) - (x-y)),1e-15);


    BOOST_CHECK_SMALL(abs(J(0,0) - (2.*x)),1e-15); // df1/dx = 2x
    BOOST_CHECK_SMALL(abs(J(0,1) - (2.*y)),1e-15); // df1/dy = 2y
    BOOST_CHECK_SMALL(abs(J(1,0) - (1.)),1e-15);   // df2/dx = 1
    BOOST_CHECK_SMALL(abs(J(1,1) - (-1.)),1e-15);  // df2/dy = -1
}



BOOST_AUTO_TEST_CASE(evaluate_system2_inplace)
{
    bertini::System sys = TwoVariableTestSystem();
    auto slp = SLP(sys);

    Vec<complex_dbl> values(2);

    values(0) = complex_dbl(0.5); // x = 0.5
    values(1) = complex_dbl(0.1); // y = 0.1




    slp.Eval(values);


    Vec<complex_dbl> f(slp.NumFunctions());
    slp.GetFuncValsInPlace<complex_dbl>(f);


    bertini::Mat<complex_dbl> J(slp.NumFunctions(), slp.NumVariables());
    slp.GetJacobianInPlace<complex_dbl>(J);


    // not returned yet -- point_d parVals, vec_d parDer,  mat_d Jp

    complex_dbl x{values(0)}, y{values(1)};

    BOOST_CHECK_SMALL(abs(f(0) - (pow(x,2)+pow(y,2)-1.)),1e-15); // x^2+y^2-1
    BOOST_CHECK_SMALL(abs(f(1) - (x-y)),1e-15);


    BOOST_CHECK_SMALL(abs(J(0,0) - (2.*x)),1e-15); // df1/dx = 2x
    BOOST_CHECK_SMALL(abs(J(0,1) - (2.*y)),1e-15); // df1/dy = 2y
    BOOST_CHECK_SMALL(abs(J(1,0) - (1.)),1e-15);   // df2/dx = 1
    BOOST_CHECK_SMALL(abs(J(1,1) - (-1.)),1e-15);  // df2/dy = -1
}



// BOOST_AUTO_TEST_CASE(evaluate){
    // Vec<complex_dbl> values(2);

    // values(0) = complex_dbl(2.0);
    // values(1) = complex_dbl(3.0);

    // Vec<complex_dbl> v = sys.Eval(values);
//  auto J = sys.Jacobian(values);

//  complex_dbl x1 = 2;
//  complex_dbl x2 = 3;

//  BOOST_CHECK_EQUAL(J(0,0), 2*x1*x2*x2);
//  BOOST_CHECK_EQUAL(J(0,1), x1*x1*2*x2);
//  BOOST_CHECK_EQUAL(v(0), 36.0);
// }



BOOST_AUTO_TEST_CASE(has_correct_size_for_three_variable)
{
    auto sys = ThreeVariableTestSystem();

    auto slp = SLP(sys);

    BOOST_CHECK_EQUAL(slp.NumFunctions(), sys.NumNaturalFunctions());
    BOOST_CHECK_EQUAL(slp.NumVariables(), sys.NumVariables());
}



BOOST_AUTO_TEST_CASE(evaluate_three_variable_system)
{
    auto sys = ThreeVariableTestSystem();

    auto slp = SLP(sys);

    Vec<complex_dbl> values(3);

    values(0) = complex_dbl(2.0);
    values(1) = complex_dbl(3.0);
    values(2) = complex_dbl(3.0);


    slp.Eval(values);

    Vec<complex_dbl> f = slp.GetFuncVals<complex_dbl>();
    bertini::Mat<complex_dbl> J = slp.GetJacobian<complex_dbl>();


    BOOST_CHECK_EQUAL(f(0), 3.); // f=x+1, x=2 ==> f=3
    BOOST_CHECK_EQUAL(f(1), 2.); // g = y-1
    BOOST_CHECK_EQUAL(f(2), 1.0); // h =z/3

    //the system is [f] = [x+1] = [1]

    // so J = matrix of partial derivatives
    //    J = [df/dx] = []

    BOOST_CHECK_EQUAL(J(0,0), 1.);
}



BOOST_AUTO_TEST_SUITE_END()


// ---- common-subexpression elimination via hash-consing ----
//
// The SLP compiler keys a node->result-slot map by node pointer and compiles each node only
// once.  Because identical subexpressions are hash-consed to a single shared node, the
// compiled program tracks the *DAG* of distinct subexpressions, not the fully-expanded
// expression tree -- so repeated/shared structure is computed once.

BOOST_AUTO_TEST_SUITE(SLP_cse)

    using Node = bertini::node::Node;
    using NaryOperator = bertini::node::NaryOperator;
    using Nd = std::shared_ptr<Node>;

    // nodes in the fully-expanded expression TREE: a shared subnode is counted once per place
    // it appears -- the work a naive, non-CSE tree-walk evaluator would do.
    std::size_t ExpandedTreeNodes(Nd const& n)
    {
        if (auto nary = std::dynamic_pointer_cast<NaryOperator const>(n))
        {
            std::size_t c = 1;
            for (auto const& op : nary->Operands())
                c += ExpandedTreeNodes(op);
            return c;
        }
        return 1;
    }

    // DISTINCT nodes (the DAG): what hash-consing + the SLP compiler actually share.
    void CollectDistinct(Nd const& n, std::set<Node const*>& seen)
    {
        if (!seen.insert(n.get()).second)
            return;
        if (auto nary = std::dynamic_pointer_cast<NaryOperator const>(n))
            for (auto const& op : nary->Operands())
                CollectDistinct(op, seen);
    }
    std::size_t DistinctNodes(Nd const& n)
    {
        std::set<Node const*> seen;
        CollectDistinct(n, seen);
        return seen.size();
    }

    std::size_t SlpSlots(bertini::System const& s)
    {
        bertini::StraightLineProgram slp(s);
        return slp.NumMemorySlots();
    }

    std::string PrintOfNode(Nd const& n)
    {
        std::ostringstream oss;
        n->print(oss);
        return oss.str();
    }

BOOST_AUTO_TEST_CASE(hash_consing_unifies_independently_built_subexpressions)
{
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    // (x+y) built twice, independently, then added: hash-consing makes them one node, so the
    // DAG has a single (x+y) even though the expanded tree repeats it.
    Nd f = (x + y) + (x + y);
    BOOST_CHECK_EQUAL(DistinctNodes(f), 4u);      // x, y, (x+y), the outer sum
    BOOST_CHECK_EQUAL(ExpandedTreeNodes(f), 7u);  // outer + 2*(sum + x + y)
}

BOOST_AUTO_TEST_CASE(cse_benchmark_squaring_chain)
{
    using bertini::node::MultOperator;
    using bertini::node::IntegerPowerOperator;

    auto x = Variable::Make("x");
    auto y = Variable::Make("y");

    std::cout << "\nCSE_TABLE_BEGIN\n";
    std::cout << "| K | polynomial degree (2^K) | SLP slots (fns+Jac) | naive multiplies (2^K-1) |\n";
    std::cout << "|--:|------------------------:|--------------------:|-------------------------:|\n";

    std::size_t prev_slots = 0;
    for (int K = 1; K <= 16; ++K)
    {
        Nd e = x + y;
        for (int i = 0; i < K; ++i)
            e = e * e;          // squaring a repeated base folds: (x+y)^(2^(i+1))

        // The chain no longer builds an exponential binary tree.  Power-folding in
        // CanonicalizeNaryOperands collapses e*e all the way to a single IntegerPower of (x+y)
        // with exponent 2^K -- possibly inside a 1-operand MultOperator wrapper (which is free in
        // the SLP).  Unwrap that wrapper, then assert the folded form.
        Nd inner = e;
        if (auto mo = std::dynamic_pointer_cast<MultOperator const>(inner))
            if (mo->NumOperands() == 1)
                inner = mo->Operands()[0];
        auto ip = std::dynamic_pointer_cast<IntegerPowerOperator const>(inner);
        BOOST_REQUIRE(ip);                                                  // folded to one power
        BOOST_CHECK_EQUAL(ip->exponent(), 1 << K);                         // exponent 2^K
        BOOST_CHECK_EQUAL(PrintOfNode(ip->Operand()), std::string("x+y")); // ...of the (x+y) base

        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x, y});
        sys.AddFunction(e);
        const auto slots = SlpSlots(sys);

        const std::size_t naive = (std::size_t{1} << K) - 1;   // multiplies a tree-walk would emit
        std::cout << "| " << K << " | " << (std::size_t{1} << K) << " | "
                  << slots << " | " << naive << " |\n";

        // The compiled program is O(K), not O(2^K): exponentiation-by-squaring emits ~a constant
        // number of instructions per level, so slots grow linearly and stay far below the naive
        // degree-many multiplies.  This is the fold + SLP win the earlier bisection motivated.
        if (K >= 5)   // slots are linear (+~5/level) while naive multiplies double; they cross at K=5
            BOOST_CHECK_LT(slots, naive);
        if (K > 1)
            BOOST_CHECK_LT(slots - prev_slots, std::size_t{16});   // bounded growth per level
        prev_slots = slots;
    }
    std::cout << "CSE_TABLE_END\n" << std::endl;
}

// Instruction-level value-numbering (SLP-compiler CSE): a computation that only coincides AFTER
// power-lowering -- e.g. the x^2 computed as an intermediate of x^3, and a standalone x^2 factor
// -- is emitted once and shared.  Node-level hash-consing alone cannot see this (the two x^2 live
// inside different IntegerPower nodes).  Fold stays ON; we toggle only value-numbering.
BOOST_AUTO_TEST_CASE(value_numbering_shares_lowered_intermediates)
{
    using bertini::SetSLPValueNumbering;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");

    // x^3*y^2 + x^2*y^2 : x^2 appears both inside x^3's squaring lowering and as a standalone factor.
    Nd f = x*x*x*y*y + x*x*y*y;

    auto compile_slots = [&](bool vn) {
        SetSLPValueNumbering(vn);
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x, y});
        sys.AddFunction(f);
        bertini::StraightLineProgram slp(sys);
        std::cerr << "\n----- value-numbering " << (vn ? "ON" : "OFF")
                  << " : " << PrintOfNode(f) << " -----\n"
                  << slp << "memory slots (fn+Jac) = " << slp.NumMemorySlots() << "\n";
        return slp.NumMemorySlots();
    };

    const auto slots_off = compile_slots(false);
    const auto slots_on  = compile_slots(true);
    SetSLPValueNumbering(true);   // restore default

    BOOST_CHECK_LT(slots_on, slots_off);   // value-numbering strictly shrinks this program
}

BOOST_AUTO_TEST_SUITE_END() // SLP_cse


// ---------------------------------------------------------------------------------------------
// Isolated SLP A/B benchmark: compile + eval time (double and mp) for the fold and value-numbering
// toggles, on a squarefree system (cyclic-5, where the fold is a no-op and VN shares the symmetric
// partial products) and a dense squared system (where the fold collapses powers).  Skipped unless
// BERTINI2_BENCH is set in the environment, so it never slows the normal suite.
BOOST_AUTO_TEST_SUITE(SLP_bench)

    using bertini::node::SetPowerFoldByDefault;
    using bertini::SetSLPValueNumbering;
    using Nd = std::shared_ptr<bertini::node::Node>;
    using Clock = std::chrono::steady_clock;

    std::shared_ptr<bertini::node::Node> V(std::string const& n){ return Variable::Make(n); }

    // cyclic-5: squarefree, symmetric -- exercises VN's partial-product sharing, not the fold.
    bertini::System MakeCyclic5()
    {
        std::vector<std::shared_ptr<bertini::node::Variable>> x;
        for (int i = 0; i < 5; ++i) x.push_back(Variable::Make("x" + std::to_string(i)));
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup(x.begin(), x.end()));
        for (int k = 1; k <= 4; ++k) {
            Nd s;
            for (int i = 0; i < 5; ++i) {
                Nd term = x[i];
                for (int j = 1; j < k; ++j) term = term * x[(i + j) % 5];
                s = (i == 0) ? term : Nd(s + term);
            }
            sys.AddFunction(s);
        }
        Nd p = x[0];
        for (int i = 1; i < 5; ++i) p = p * x[i];
        sys.AddFunction(p - bertini::node::Integer::Make(1));
        return sys;
    }

    // a dense system with squared/high-power factors -- exercises the fold (x*x -> x^2) and the
    // sharing of those powers between the functions and their Jacobian.
    bertini::System MakeDenseSquared()
    {
        auto x = V("x"), y = V("y"), z = V("z");
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{
            std::dynamic_pointer_cast<bertini::node::Variable>(x),
            std::dynamic_pointer_cast<bertini::node::Variable>(y),
            std::dynamic_pointer_cast<bertini::node::Variable>(z)});
        sys.AddFunction(x*x*x*x + y*y*y*y - z*z);
        sys.AddFunction(x*x*y*y + x*x*x*y - z*z*z);
        sys.AddFunction(x*y*y*z + x*x*z*z - y*y*y);
        return sys;
    }

    template<typename NumT>
    double TimeEvalNs(bertini::StraightLineProgram& slp, int nvars, std::size_t iters)
    {
        Vec<NumT> v(nvars);
        for (int i = 0; i < nvars; ++i) v(i) = NumT(0.6 + 0.13 * i, -0.2 + 0.07 * i);
        slp.Eval(v);                                   // warm up (first eval compiles/caches)
        auto t0 = Clock::now();
        for (std::size_t m = 0; m < iters; ++m) slp.Eval(v);
        auto t1 = Clock::now();
        return std::chrono::duration<double, std::nano>(t1 - t0).count() / double(iters);
    }

BOOST_AUTO_TEST_CASE(slp_ab_timing)
{
    if (!std::getenv("BERTINI2_BENCH")) return;

    struct Case { const char* name; bertini::System (*build)(); int nvars; };
    std::vector<Case> cases{
        { "cyclic-5     ", &MakeCyclic5,      5 },
        { "dense-squared", &MakeDenseSquared, 3 },
    };
    const std::size_t iters_d = 300000, iters_mp = 20000;
    const unsigned mp_prec = 50;

    std::cout << "\nSLP_BENCH_BEGIN  (double x" << iters_d << ", mp@" << mp_prec
              << "digits x" << iters_mp << "; ns/eval, lower=better)\n";
    std::cout << "| system | fold | VN | slots | compile us | eval-double ns | eval-mp ns |\n";
    std::cout << "|--------|------|----|------:|-----------:|---------------:|-----------:|\n";

    for (auto const& c : cases)
        for (int fold = 0; fold <= 1; ++fold)
            for (int vn = 0; vn <= 1; ++vn)
            {
                SetPowerFoldByDefault(fold);
                SetSLPValueNumbering(vn);

                bertini::System sys = c.build();                 // built under the fold setting

                auto tc0 = Clock::now();
                bertini::StraightLineProgram slp(sys);           // compiled under the VN setting
                auto tc1 = Clock::now();
                const double compile_us = std::chrono::duration<double, std::micro>(tc1 - tc0).count();
                const auto slots = slp.NumMemorySlots();

                const double ns_d = TimeEvalNs<complex_dbl>(slp, c.nvars, iters_d);

                bertini::DefaultPrecision(mp_prec);
                const double ns_mp = TimeEvalNs<complex_mp>(slp, c.nvars, iters_mp);

                std::cout << "| " << c.name << " | " << (fold ? "on " : "off")
                          << "  | " << (vn ? "on" : "off") << " | " << slots
                          << " | " << std::fixed << std::setprecision(1) << compile_us
                          << " | " << std::setprecision(1) << ns_d
                          << " | " << std::setprecision(0) << ns_mp << " |\n";
            }
    std::cout << "SLP_BENCH_END\n" << std::endl;

    SetPowerFoldByDefault(true);
    SetSLPValueNumbering(true);
}

BOOST_AUTO_TEST_SUITE_END() // SLP_bench


// ---- freeze-set tape partition (ADR-0027) ----
//
// The compiler stably reorders the instruction tape so every constant-only ("frozen")
// instruction precedes every variable-dependent ("live") one.  A point-only re-evaluation
// then skips the frozen prologue (reusing the constants already in memory), and the whole
// tape runs only when the constants are not yet valid for the working precision.

BOOST_AUTO_TEST_SUITE(SLP_freeze_partition)

using bertini::node::Integer;
using complex_mp = bertini::complex_mp;

    // f = x + sin(1): sin(1) is a constant unary operation -> a frozen instruction.
    bertini::System ConstantSubexpressionSystem()
    {
        auto x = Variable::Make("x");
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x});
        sys.AddFunction(x + sin(Integer::Make(1)));
        return sys;
    }

BOOST_AUTO_TEST_CASE(constant_subexpression_yields_a_frozen_prologue)
{
    auto slp = SLP(ConstantSubexpressionSystem());
    // sin(1) compiles to at least one frozen instruction, so the live segment does not start at 0.
    BOOST_CHECK_GT(slp.FirstLiveInstructionOffset(), 0u);
}

BOOST_AUTO_TEST_CASE(no_constant_operator_means_no_prologue)
{
    auto x = Variable::Make("x");
    bertini::System sys;
    sys.AddVariableGroup(bertini::VariableGroup{x});
    sys.AddFunction(x * x); // every instruction depends on x -> nothing frozen
    auto slp = SLP(sys);
    BOOST_CHECK_EQUAL(slp.FirstLiveInstructionOffset(), 0u);
}

// Skipping the frozen prologue on a point-only change must not corrupt the result: the
// constant stays in memory and the second eval (at a new point) reuses it.
BOOST_AUTO_TEST_CASE(point_only_change_reuses_constants_correctly)
{
    auto slp = SLP(ConstantSubexpressionSystem());

    const double s1 = std::sin(1.0);

    Vec<complex_dbl> p(1);
    p(0) = complex_dbl(2.0);
    slp.Eval(p);
    BOOST_CHECK_CLOSE(slp.GetFuncVals<complex_dbl>()(0).real(), 2.0 + s1, 1e-10);

    p(0) = complex_dbl(5.0); // point-only change: prologue skipped, sin(1) reused
    slp.Eval(p);
    BOOST_CHECK_CLOSE(slp.GetFuncVals<complex_dbl>()(0).real(), 5.0 + s1, 1e-10);

    p(0) = complex_dbl(2.0); // back again
    slp.Eval(p);
    BOOST_CHECK_CLOSE(slp.GetFuncVals<complex_dbl>()(0).real(), 2.0 + s1, 1e-10);
}

// A precision change must invalidate the frozen prologue so the constant is recomputed at the
// new precision.  The tolerance (1e-40) is tighter than the original precision (30 digits): if
// invalidation were broken and sin(1) stayed at 30-digit accuracy, this would fail.
BOOST_AUTO_TEST_CASE(precision_change_recomputes_constants)
{
    auto sys = ConstantSubexpressionSystem();

    bertini::DefaultPrecision(30);
    Vec<complex_mp> p30(1);
    p30(0) = complex_mp(2);
    auto f30 = sys.Eval(p30);
    BOOST_CHECK(abs(f30(0) - (complex_mp(2) + sin(complex_mp(1)))) < 1e-25);

    bertini::DefaultPrecision(50);
    Vec<complex_mp> p50(1);
    p50(0) = complex_mp(2);
    auto f50 = sys.Eval(p50);
    // sin(1) recomputed at 50 digits -> accurate well past 30 digits.
    BOOST_CHECK(abs(f50(0) - (complex_mp(2) + sin(complex_mp(1)))) < 1e-40);
}

BOOST_AUTO_TEST_SUITE_END() // SLP_freeze_partition



// ADR-0034: real-valued subexpressions evaluate in the cheaper real banks (NumType::Real), and the
// result must equal the all-complex evaluation.  The rest of the C++ suite is the broad equivalence
// gate (it solves/tracks integer- and rational-coefficient systems through the SLP); here we confirm
// the inference is actually LIVE (not a silent all-Complex no-op) and that the mixed real-coefficient
// x complex-variable path is numerically correct, at double and multiprecision.
BOOST_AUTO_TEST_SUITE(SLP_tiered_numtype)

using complex_mp = bertini::complex_mp;

    bertini::System ParseSLPSys(std::string const& str){
        bertini::System sys;
        [[maybe_unused]] bool ok = bertini::parsing::classic::parse(str.begin(), str.end(), sys);
        return sys;
    }
    // f = 3*x^2 + 2 : integer coefficients 3 and 2 are real, x is complex.
    const std::string kRealCoeffSys = "function f; variable_group x; f = 3*x^2 + 2;";

// An integer-coefficient system must infer at least one Real slot -- otherwise the tier machinery
// would be a silent no-op and there would be no speedup.
BOOST_AUTO_TEST_CASE(integer_coeff_system_infers_real_slots)
{
    auto slp = SLP(ParseSLPSys(kRealCoeffSys));
    BOOST_CHECK_GT(slp.NumRealSlots(), size_t(0));
}

// Evaluated at a genuinely complex point, the real-coefficient * complex-variable path must produce
// the correct complex value (and Jacobian) -- i.e. the imaginary part propagates through the mixed
// real*complex arithmetic.  x = 1+i:  3*(1+i)^2 + 2 = 3*(2i) + 2 = 2 + 6i;  df/dx = 6x = 6 + 6i.
BOOST_AUTO_TEST_CASE(real_tier_mixed_eval_correct_double)
{
    auto slp = SLP(ParseSLPSys(kRealCoeffSys));
    BOOST_REQUIRE_GT(slp.NumRealSlots(), size_t(0));

    Vec<complex_dbl> x(1); x(0) = complex_dbl(1.0, 1.0);
    slp.Eval(x);
    auto f = slp.GetFuncVals<complex_dbl>();
    auto J = slp.GetJacobian<complex_dbl>();
    BOOST_CHECK_SMALL(abs(f(0)   - complex_dbl(2.0, 6.0)), 1e-13);
    BOOST_CHECK_SMALL(abs(J(0,0) - complex_dbl(6.0, 6.0)), 1e-13);
}

// Same, at multiprecision: the real_mp bank carries the coefficients at the working precision.
BOOST_AUTO_TEST_CASE(real_tier_mixed_eval_correct_mp)
{
    auto slp = SLP(ParseSLPSys(kRealCoeffSys));
    Vec<complex_mp> x(1); x(0) = complex_mp(1, 1);
    slp.Eval(x);
    auto f = slp.GetFuncVals<complex_mp>();
    BOOST_CHECK(abs(f(0) - complex_mp(2, 6)) < 1e-40);
}

// In double, Add, Subtract, Multiply, Assign and Negate on complex slots take a short path in the
// evaluation loop, and every other instruction the general switch.  This system needs both in one
// evaluation: f1 and f2 are complex arithmetic only, 2*x and x/2 - 1 have a real operand.  The point
// has dyadic parts, so every value is exact in double and is checked for equality.
BOOST_AUTO_TEST_CASE(short_path_and_general_switch_evaluate_exactly_together_double)
{
    auto slp = SLP(ParseSLPSys("function f1, f2, f3, f4; variable_group x, y, z;"
                               "f1 = x*y - z; f2 = -x + y*z; f3 = 2*x + y; f4 = x/2 - 1;"));
    BOOST_REQUIRE_GT(slp.NumRealSlots(), size_t(0));

    Vec<complex_dbl> v(3);
    v << complex_dbl(1.5, 2), complex_dbl(-0.5, 0.25), complex_dbl(3, -1);
    slp.Eval(v);
    auto f = slp.GetFuncVals<complex_dbl>();
    auto J = slp.GetJacobian<complex_dbl>();

    BOOST_CHECK_EQUAL(f(0), complex_dbl(-4.25, 0.375));   // x*y - z
    BOOST_CHECK_EQUAL(f(1), complex_dbl(-2.75, -0.75));   // -x + y*z
    BOOST_CHECK_EQUAL(f(2), complex_dbl(2.5, 4.25));      // 2*x + y
    BOOST_CHECK_EQUAL(f(3), complex_dbl(-0.25, 1));       // x/2 - 1

    Mat<complex_dbl> expected(4, 3);
    expected << complex_dbl(-0.5, 0.25), complex_dbl(1.5, 2), complex_dbl(-1, 0),
                complex_dbl(-1, 0),      complex_dbl(3, -1),  complex_dbl(-0.5, 0.25),
                complex_dbl(2, 0),       complex_dbl(1, 0),   complex_dbl(0, 0),
                complex_dbl(0.5, 0),     complex_dbl(0, 0),   complex_dbl(0, 0);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 3; ++j)
            BOOST_CHECK_MESSAGE(J(i, j) == expected(i, j),
                                "J(" << i << "," << j << ") = " << J(i, j) << ", expected " << expected(i, j));
}

// Regression: the tier dispatch builds complex temporaries when promoting a real operand to complex
// (Power/sqrt/log/...).  Boost inits a fresh mpc at the thread-default precision, which on the eval
// path is not guaranteed to be the working precision -- if it is 0, mpc_init2 aborts.  Eval pins the
// thread precision to the working precision first.  Exercises the promotion paths at mp precision:
// x/y's Jacobian (-x/y^2) promotes a real exponent constant, and sqrt/log/x^3 are the escape ops.
BOOST_AUTO_TEST_CASE(mp_promotion_paths_evaluate_correctly)
{
    bertini::DefaultPrecision(40);
    auto slp = SLP(ParseSLPSys("function f; variable_group x, y; f = x/y;"));
    slp.Precision(40);

    Vec<complex_mp> pt(2);
    pt(0) = complex_mp(6); pt(1) = complex_mp(2);
    slp.Eval(pt);
    auto f = slp.GetFuncVals<complex_mp>();
    auto J = slp.GetJacobian<complex_mp>();         // -x/y^2 promotes a real exponent constant

    BOOST_CHECK(abs(f(0)   - complex_mp(3)) < 1e-30);             // 6/2 = 3
    BOOST_CHECK(abs(J(0,0) - complex_mp(1) / complex_mp(2)) < 1e-30); // d(x/y)/dx = 1/y = 1/2

    auto g = SLP(ParseSLPSys("function f; variable_group x; f = sqrt(x) + log(x) + x^3;"));
    g.Precision(40);
    Vec<complex_mp> q(1); q(0) = complex_mp(4);
    g.Eval(q);
    auto gf = g.GetFuncVals<complex_mp>();
    using std::sqrt; using std::log;
    BOOST_CHECK(abs(gf(0) - (sqrt(complex_mp(4)) + log(complex_mp(4)) + complex_mp(64))) < 1e-30);
}

// A change of precision makes the constants at the new precision, whatever precision the thread
// has: pi produced at the thread's 30 digits and then given 100 had 30 of them right.
BOOST_AUTO_TEST_CASE(a_change_of_precision_makes_the_constants_at_the_new_precision)
{
    bertini::DefaultPrecision(30);
    auto slp = SLP(ParseSLPSys("function f; variable_group x; f = x - pi;"));

    Vec<complex_mp> pt(1);
    complex_mp minus_pi;
    {
        const bertini::ScopedThreadPrecision high(100);
        pt(0) = complex_mp(0);
        minus_pi = -complex_mp(boost::math::constants::pi<bertini::real_mp>());
    }

    {
        const bertini::ScopedThreadPrecision low(30);
        slp.Eval(pt);                       // the program moves to the point's 100 digits
    }
    auto f = slp.GetFuncVals<complex_mp>();

    const bertini::ScopedThreadPrecision high(100);
    BOOST_CHECK_EQUAL(bertini::Precision(f(0)), 100u);
    BOOST_CHECK(abs(f(0) - minus_pi) < bertini::real_mp("1e-98"));
}

// Opt-in A/B speedup benchmark (ADR-0034 gate).  Skipped unless BERTINI_SLP_BENCH is set, so it adds
// no time to normal runs.  Builds the SAME real-coefficient-heavy system twice -- once with tiers
// forced off (all-complex baseline) and once on -- and times N evaluations of function + Jacobian at
// high mpfr precision, where mpfr-complex arithmetic dominates.  Run with:
//   BERTINI_SLP_BENCH=1 ./build/core/test_system --run_test=SLP_tiered_numtype/tier_speedup_benchmark
BOOST_AUTO_TEST_CASE(tier_speedup_benchmark)
{
    if (!std::getenv("BERTINI_SLP_BENCH")) { BOOST_CHECK(true); return; }

    using real_mp = bertini::real_mp;
    // Generate an nv-variable, nv-function dense integer-coefficient system (degree up to `deg`),
    // so the benchmark can scale: bigger systems do more arithmetic per eval, shrinking the fixed
    // per-eval overhead (allocations, output extraction) relative to the tiered arithmetic.
    const char* nvenv = std::getenv("BERTINI_SLP_BENCH_NVARS");
    const int nv  = nvenv ? std::atoi(nvenv) : 4;
    const int deg = 5;
    // zero-padded names (x00, x01, ...) so no name is a prefix of another (x1 vs x10 confuses the parser)
    auto vn = [](int i){ char b[8]; std::snprintf(b, sizeof b, "x%03d", i); return std::string(b); };
    auto fn = [](int i){ char b[8]; std::snprintf(b, sizeof b, "f%03d", i); return std::string(b); };
    auto make_system = [&]() -> std::string {
        std::string s = "function ";
        for (int i = 0; i < nv; ++i) s += fn(i) + (i + 1 < nv ? "," : "; ");
        s += "variable_group ";
        for (int i = 0; i < nv; ++i) s += vn(i) + (i + 1 < nv ? "," : "; ");
        int c = 2;
        for (int i = 0; i < nv; ++i) {
            s += fn(i) + " = ";
            for (int j = 0; j < nv; ++j)  // one power term per variable
                s += std::to_string(c++) + "*" + vn(j) + "^" + std::to_string((j % deg) + 2) + " + ";
            for (int j = 0; j + 1 < nv; ++j)  // cross terms
                s += std::to_string(c++) + "*" + vn(j) + "*" + vn(j + 1) + " + ";
            s += std::to_string(c++) + "; ";
        }
        return s;
    };
    const std::string dense = make_system();

    const char* penv = std::getenv("BERTINI_SLP_BENCH_PREC");
    const char* nenv = std::getenv("BERTINI_SLP_BENCH_N");
    const unsigned prec = penv ? static_cast<unsigned>(std::atoi(penv)) : 256;
    const int N = nenv ? std::atoi(nenv) : 400;

    auto run = [&](bool tiers) -> double {
        bertini::SLPProgram::tiers_enabled_ = tiers;
        bertini::DefaultPrecision(prec);
        auto sys = ParseSLPSys(dense);
        SLP slp(sys);
        slp.Precision(prec);

        Vec<complex_mp> pt(nv);
        for (int j = 0; j < nv; ++j) pt(j) = complex_mp(real_mp(j + 2), real_mp(j + 1));
        slp.Eval(pt); (void)slp.GetFuncVals<complex_mp>();  // warm the frozen prologue

        complex_mp sink(0);
        auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < N; ++i) {
            pt(0) = complex_mp(real_mp(i % 7 + 2), real_mp(i % 5 + 1));
            slp.Eval(pt);
            auto f = slp.GetFuncVals<complex_mp>();
            auto J = slp.GetJacobian<complex_mp>();
            sink += f(0) + J(0,0);
        }
        auto t1 = std::chrono::steady_clock::now();
        std::cout << "  [tiers=" << tiers << " real_slots=" << slp.NumRealSlots()
                  << " sink=" << sink.real() << "]\n";
        return std::chrono::duration<double>(t1 - t0).count();
    };

    // DOUBLE precision -- where the AMP tracker spends most of its time, and the worst case for
    // per-op dispatch overhead (cheap hardware arithmetic, so the slot_numtype_ branches dominate).
    const char* ndenv = std::getenv("BERTINI_SLP_BENCH_NDBL");
    const int Nd = ndenv ? std::atoi(ndenv) : 100000;
    auto run_dbl = [&](bool tiers) -> double {
        bertini::SLPProgram::tiers_enabled_ = tiers;
        auto sys = ParseSLPSys(dense);
        SLP slp(sys);
        Vec<complex_dbl> pt(nv);
        for (int j = 0; j < nv; ++j) pt(j) = complex_dbl(j + 2, j + 1);
        slp.Eval(pt); (void)slp.GetFuncVals<complex_dbl>();

        complex_dbl sink(0);
        auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < Nd; ++i) {
            pt(0) = complex_dbl(i % 7 + 2, i % 5 + 1);
            slp.Eval(pt);
            auto f = slp.GetFuncVals<complex_dbl>();
            auto J = slp.GetJacobian<complex_dbl>();
            sink += f(0) + J(0,0);
        }
        auto t1 = std::chrono::steady_clock::now();
        std::cout << "  [dbl tiers=" << tiers << " real_slots=" << slp.NumRealSlots()
                  << " sink=" << sink.real() << "]\n";
        return std::chrono::duration<double>(t1 - t0).count();
    };
    const double d_off = run_dbl(false);
    const double d_on  = run_dbl(true);

    const double off = run(false);
    const double on  = run(true);
    bertini::SLPProgram::tiers_enabled_ = true;  // restore default

    std::cout << "\n=== SLP tier benchmark (4 fns / 4 vars) ===\n"
              << "  DOUBLE  (N=" << Nd << " evals of f+J):\n"
              << "    tiers OFF: " << d_off << " s    tiers ON: " << d_on
              << " s    speedup: " << (d_off / d_on) << "x\n"
              << "  MPFR prec=" << prec << " digits (N=" << N << " evals of f+J):\n"
              << "    tiers OFF: " << off << " s    tiers ON: " << on
              << " s    speedup: " << (off / on) << "x\n\n";
    BOOST_CHECK(true);
}

// Probe the user's hypothesis: is real_mp * complex_mp actually cheaper than complex*complex, or
// does Boost.Multiprecision promote the real operand to complex first (4 muls, no saving)?  And how
// much of mpfr cost is the multiply vs. number management?  Opt-in via BERTINI_SLP_BENCH.
BOOST_AUTO_TEST_CASE(mpfr_raw_op_microbench)
{
    if (!std::getenv("BERTINI_SLP_BENCH")) { BOOST_CHECK(true); return; }
    using real_mp = bertini::real_mp;
    const char* penv = std::getenv("BERTINI_SLP_BENCH_PREC");
    const unsigned prec = penv ? static_cast<unsigned>(std::atoi(penv)) : 256;
    const char* menv = std::getenv("BERTINI_SLP_BENCH_M");
    const long M = menv ? std::atol(menv) : 1000000;
    bertini::DefaultPrecision(prec);

    complex_mp ac(real_mp("1.2345"), real_mp("5.6789"));
    complex_mp bc(real_mp("9.8765"), real_mp("4.3210"));
    complex_mp zc(0); bertini::Precision(zc, prec);
    real_mp ar("3.14159"), br("2.71828"), zr(0);

    complex_mp sink(0); bertini::Precision(sink, prec);
    real_mp rsink(0);
    auto timeit = [&](auto&& f){
        auto t0 = std::chrono::steady_clock::now();
        for (long i = 0; i < M; ++i) f();
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    const double t_cc = timeit([&]{ zc = ac * bc; sink += zc; });  // complex * complex
    const double t_rc = timeit([&]{ zc = ar * bc; sink += zc; });  // real * complex (tier hot path)
    const double t_rr = timeit([&]{ zr = ar * br; rsink += zr; }); // real * real

    std::cout << "\n=== raw mpfr multiply microbench (prec=" << prec << ", M=" << M
              << ", sink=" << sink.real() << "/" << rsink << ") ===\n"
              << "  complex*complex: " << t_cc << " s\n"
              << "  real*complex:    " << t_rc << " s   (rc/cc = " << (t_rc / t_cc) << ")\n"
              << "  real*real:       " << t_rr << " s   (rr/cc = " << (t_rr / t_cc) << ")\n"
              << "  => " << (t_rc / t_cc < 0.8 ? "real*complex IS cheaper -- tier helps arithmetic"
                                               : "real*complex ~ complex*complex -- Boost promotes; no arithmetic win")
              << "\n\n";
    BOOST_CHECK(true);
}

    // A counting GMP allocator: delegates to std malloc/realloc/free (so blocks stay interchangeable
    // with the default GMP allocator) while tallying calls.  Used to quantify mpfr churn per eval.
    std::atomic<long> g_alloc{0}, g_realloc{0}, g_free{0}, g_bytes{0};
    void* counting_alloc(size_t n)                       { ++g_alloc;  g_bytes += static_cast<long>(n); return std::malloc(n); }
    void* counting_realloc(void* p, size_t /*o*/, size_t n){ ++g_realloc; return std::realloc(p, n); }
    void  counting_free(void* p, size_t /*n*/)           { ++g_free;   std::free(p); }

// Quantify the mpfr allocation churn of the live eval segment (the user's hypothesis: alloc/dealloc,
// not op-count, is the mp performance limit).  Counts malloc/realloc/free per eval of f+J at mp
// precision.  Opt-in via BERTINI_SLP_BENCH.
BOOST_AUTO_TEST_CASE(mpfr_alloc_churn_per_eval)
{
    if (!std::getenv("BERTINI_SLP_BENCH")) { BOOST_CHECK(true); return; }
    using real_mp = bertini::real_mp;
    const char* penv = std::getenv("BERTINI_SLP_BENCH_PREC");
    const unsigned prec = penv ? static_cast<unsigned>(std::atoi(penv)) : 256;
    bertini::DefaultPrecision(prec);

    const char* sysenv = std::getenv("BERTINI_SLP_BENCH_SYS");
    auto sys_for_slp = ParseSLPSys(sysenv ? sysenv :
        "function f0,f1,f2,f3; variable_group x0,x1,x2,x3; "
        "f0 = 3*x0^4 + 5*x1^3 + 7*x2^2 + 11*x3^5 + 2*x0*x1*x2 - 13*x2*x3 + 17*x0 - 19; "
        "f1 = 23*x1^4 + 29*x2^3 + 31*x0^2 + 37*x3 + 41*x0*x2*x3 - 43*x0*x1 + 47; "
        "f2 = 53*x2^4 + 59*x3^3 + 61*x0^2 + 67*x1^5 + 71*x1*x2*x3 - 73*x0*x3 + 79; "
        "f3 = 83*x3^4 + 89*x0^3 + 97*x1^2 + 101*x2^4 + 103*x0*x1*x3 - 107*x1*x2 + 109;");
    auto slp = SLP(sys_for_slp);
    if (std::getenv("BERTINI_SLP_DUMP")) std::cout << "\n----- SLP -----\n" << slp << "\n---------------\n";
    slp.Precision(prec);
    const int nvars = static_cast<int>(slp.NumVariables());
    Vec<complex_mp> pt(nvars);
    for (int j = 0; j < nvars; ++j) pt(j) = complex_mp(real_mp(j + 2), real_mp(j + 1));
    slp.Eval(pt); (void)slp.GetFuncVals<complex_mp>(); (void)slp.GetJacobian<complex_mp>();  // warm prologue

    // install the counting allocator (blocks stay malloc/free-compatible, so mixing is safe)
    void* (*oa)(size_t); void* (*ora)(void*, size_t, size_t); void (*ofr)(void*, size_t);
    mp_get_memory_functions(&oa, &ora, &ofr);
    mp_set_memory_functions(counting_alloc, counting_realloc, counting_free);

    const int N = 200;
    // Pre-build the varying inputs OUTSIDE the counted region -- constructing complex_mp/real_mp
    // allocates, and we must not attribute that to eval.  Assigning a prebuilt value is alloc-free.
    std::vector<complex_mp> inputs;
    for (int i = 0; i < N; ++i) inputs.push_back(complex_mp(real_mp(i % 7 + 2), real_mp(i % 5 + 1)));

    // (a) eval live segment only
    g_alloc = g_realloc = g_free = 0;
    for (int i = 0; i < N; ++i) { pt(0) = inputs[i]; slp.Eval(pt); }
    const double e_malloc = double(g_alloc)/N, e_realloc = double(g_realloc)/N, e_free = double(g_free)/N;
    // (b) eval + output extraction (GetFuncVals + GetJacobian build Eigen Vec/Mat<mpc>)
    g_alloc = g_realloc = g_free = 0;
    for (int i = 0; i < N; ++i) {
        pt(0) = inputs[i];
        slp.Eval(pt); (void)slp.GetFuncVals<complex_mp>(); (void)slp.GetJacobian<complex_mp>();
    }
    const double t_malloc = double(g_alloc)/N, t_realloc = double(g_realloc)/N, t_free = double(g_free)/N;
    mp_set_memory_functions(oa, ora, ofr);         // restore

    std::cout << "\n=== mpfr alloc churn (prec=" << prec << ", N=" << N << ", 4 fns/4 vars) ===\n"
              << "  eval only        : malloc=" << e_malloc << " realloc=" << e_realloc << " free=" << e_free << "\n"
              << "  eval + extraction: malloc=" << t_malloc << " realloc=" << t_realloc << " free=" << t_free << "\n"
              << "  extraction adds  : malloc=" << (t_malloc-e_malloc) << " realloc=" << (t_realloc-e_realloc) << "\n\n";
    BOOST_CHECK(true);
}

// How many heap ops does a single raw mpc/mpfr op cost?  Tells us how much of the eval churn is
// Boost's per-op INTERNAL scratch (which only a pooling allocator can fix) vs our own temporaries.
BOOST_AUTO_TEST_CASE(mpfr_alloc_per_raw_op)
{
    if (!std::getenv("BERTINI_SLP_BENCH")) { BOOST_CHECK(true); return; }
    using real_mp = bertini::real_mp;
    const char* penv = std::getenv("BERTINI_SLP_BENCH_PREC");
    const unsigned prec = penv ? static_cast<unsigned>(std::atoi(penv)) : 256;
    bertini::DefaultPrecision(prec);
    const long M = 5000;

    complex_mp a(real_mp("1.5"), real_mp("2.5")), b(real_mp("3.5"), real_mp("4.5")), c(0);
    bertini::Precision(c, prec);

    void* (*oa)(size_t); void* (*ora)(void*, size_t, size_t); void (*ofr)(void*, size_t);
    mp_get_memory_functions(&oa, &ora, &ofr);
    auto measure = [&](const char* label, auto&& op){
        mp_set_memory_functions(counting_alloc, counting_realloc, counting_free);
        g_alloc = g_realloc = g_free = 0;
        for (long i = 0; i < M; ++i) op();
        mp_set_memory_functions(oa, ora, ofr);
        std::cout << "  " << label << ": malloc=" << double(g_alloc)/M
                  << " realloc=" << double(g_realloc)/M << " free=" << double(g_free)/M << "\n";
    };
    std::cout << "\n=== heap ops per raw op (prec=" << prec << ", into a preallocated dest) ===\n";
    real_mp r("2.5"); bertini::Precision(r, prec);
    measure("c = a * b   (complex*complex)    ", [&]{ c = a * b; });
    measure("c = a * a   (SQUARING, aliased)  ", [&]{ c = a * a; });
    measure("c = a + b   (complex+complex)    ", [&]{ c = a + b; });
    measure("c = r * a   (real*complex MIXED) ", [&]{ c = r * a; });
    measure("c = r + a   (real+complex MIXED) ", [&]{ c = r + a; });
    measure("c = a * r   (complex*real MIXED) ", [&]{ c = a * r; });
    measure("c = a       (copy / Assign)      ", [&]{ c = a; });
    measure("c = mul-lambda(a,b) (eval binop) ", [&]{ c = [](auto const& x, auto const& y){ return x*y; }(a, b); });
    measure("c = (-x)-lambda(a)  (eval Negate)", [&]{ c = [](auto const& x){ return -x; }(a); });
    measure("c = pow(a,4)(IntPower)           ", [&]{ c = pow(a, 4); });
    // in-place exponentiation by squaring with one reused scratch -- the proposed IntPower replacement
    measure("c = a^4 by squaring (1 scratch)  ", [&]{
        static thread_local complex_mp base; bertini::Precision(base, prec);
        base = a; c = a; for (int k = 1; k < 4; ++k) c *= base;   // simple repeated multiply (alloc-free?)
    });
    BOOST_CHECK(true);
}

// Is the lowered O(n) repeated-multiply actually faster than the transcendental pow(complex,complex)?
// Find the crossover exponent above which we should stop lowering and keep a general pow.  Opt-in.
BOOST_AUTO_TEST_CASE(power_method_crossover)
{
    if (!std::getenv("BERTINI_SLP_BENCH")) { BOOST_CHECK(true); return; }
    using real_mp = bertini::real_mp;
    const char* penv = std::getenv("BERTINI_SLP_BENCH_PREC");
    const unsigned prec = penv ? static_cast<unsigned>(std::atoi(penv)) : 256;
    bertini::DefaultPrecision(prec);
    complex_mp base(real_mp("1.3"), real_mp("0.7")), basec(0), acc(0), tmp(0), result(0);
    for (auto* p : {&base, &basec, &acc, &tmp, &result}) bertini::Precision(*p, prec);
    basec = base;
    const long M = 5000;
    auto timeit = [&](auto&& f){ auto t0 = std::chrono::steady_clock::now();
        for (long i = 0; i < M; ++i) f();
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / M * 1e6; };  // us/op

    std::cout << "\n=== power method crossover (prec=" << prec << " digits, us per op) ===\n";
    std::cout << "   n | repeated-mul | pow(c,int) | pow(c,complex) | mul faster than pow(c,c)?\n";
    for (int n : {2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96}) {
        complex_mp en(n); bertini::Precision(en, prec);
        const double t_mul = timeit([&]{ acc = base; for (int k = 2; k <= n; ++k) { tmp = acc * basec; acc.swap(tmp); } result.swap(acc); });
        const double t_pi  = timeit([&]{ result = pow(base, n); });
        const double t_pc  = timeit([&]{ result = pow(base, en); });
        std::cout << "  " << (n<10?" ":"") << n << " | " << t_mul << "      | " << t_pi
                  << "    | " << t_pc << "      | " << (t_mul < t_pc ? "yes" : "NO -- pow wins") << "\n";
    }
    BOOST_CHECK(true);
}

BOOST_AUTO_TEST_SUITE_END() // SLP_tiered_numtype




// The program computes the functions, the Jacobian and dH/dt in one pass, so asking for any of them
// at a point already evaluated must not run it again -- and anything that could change an output
// (a changed input, its sign of zero, its precision) must.
BOOST_AUTO_TEST_SUITE(SLP_evaluates_once_per_point)

using complex_mp = bertini::complex_mp;
using bertini::node::Integer;

    // f = x^2 t + 3x, g = x - t: functions, Jacobian and dH/dt all nonzero.
    bertini::System PathSystem()
    {
        auto x = Variable::Make("x");
        auto t = Variable::Make("t");
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x});
        sys.AddPathVariable(t);
        sys.AddFunction(pow(x, 2) * t + Integer::Make(3) * x);
        sys.AddFunction(x - t);
        return sys;
    }

    // f = log(x): its branch cut is the negative real axis, where the sign of a zero imaginary part
    // decides the answer, +pi i or -pi i.
    bertini::System LogSystem()
    {
        auto x = Variable::Make("x");
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x});
        sys.AddFunction(log(x));
        return sys;
    }

    // f = x / 3: a value that needs every digit of the working precision.
    bertini::System ThirdSystem()
    {
        auto x = Variable::Make("x");
        bertini::System sys;
        sys.AddVariableGroup(bertini::VariableGroup{x});
        sys.AddFunction(x / Integer::Make(3));
        return sys;
    }

BOOST_AUTO_TEST_CASE(the_jacobian_and_dh_dt_at_one_point_cost_one_evaluation)
{
    auto slp = SLP(PathSystem());
    Vec<complex_dbl> x(1);
    x(0) = complex_dbl(2, 1);
    const complex_dbl t(0.5, -0.25);

    slp.SetVariableValues(x);
    slp.SetPathVariable(t);
    auto J = slp.GetJacobian<complex_dbl>();
    const auto after_first = slp.NumEvaluations();
    auto dt = slp.GetTimeDeriv<complex_dbl>();
    auto f = slp.GetFuncVals<complex_dbl>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);

    // handing it the same point again, as the tracker's next call does, is not a new point
    slp.SetVariableValues(x);
    slp.SetPathVariable(t);
    (void)slp.GetJacobian<complex_dbl>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);

    // and the outputs are the right ones
    BOOST_CHECK_SMALL(std::abs(f(0) - (x(0) * x(0) * t + 3.0 * x(0))), 1e-14);
    BOOST_CHECK_SMALL(std::abs(J(0, 0) - (2.0 * x(0) * t + 3.0)), 1e-14);
    BOOST_CHECK_SMALL(std::abs(dt(0) - x(0) * x(0)), 1e-14);
    BOOST_CHECK_SMALL(std::abs(dt(1) - complex_dbl(-1)), 1e-14);

    // a new point, or a new time, is evaluated afresh
    x(0) = complex_dbl(-1, 3);
    slp.SetVariableValues(x);
    BOOST_CHECK_SMALL(std::abs(slp.GetFuncVals<complex_dbl>()(0) - (x(0) * x(0) * t + 3.0 * x(0))), 1e-14);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 1);

    const complex_dbl t2(0.125, 0);
    slp.SetPathVariable(t2);
    BOOST_CHECK_SMALL(std::abs(slp.GetFuncVals<complex_dbl>()(0) - (x(0) * x(0) * t2 + 3.0 * x(0))), 1e-14);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 2);
}

BOOST_AUTO_TEST_CASE(the_jacobian_and_dh_dt_at_one_point_cost_one_evaluation_mp)
{
    bertini::DefaultPrecision(30);
    auto slp = SLP(PathSystem());
    Vec<complex_mp> x(1);
    x(0) = complex_mp(2, 1);
    const complex_mp t(complex_mp(1) / 3);

    slp.SetVariableValues(x);
    slp.SetPathVariable(t);
    auto J = slp.GetJacobian<complex_mp>();
    const auto after_first = slp.NumEvaluations();
    auto dt = slp.GetTimeDeriv<complex_mp>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);

    slp.SetVariableValues(x);
    slp.SetPathVariable(t);
    (void)slp.GetFuncVals<complex_mp>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first);

    BOOST_CHECK(abs(J(0, 0) - (2 * x(0) * t + 3)) < 1e-27);
    BOOST_CHECK(abs(dt(0) - x(0) * x(0)) < 1e-27);

    x(0) = complex_mp(2, -1);
    slp.SetVariableValues(x);
    BOOST_CHECK(abs(slp.GetJacobian<complex_mp>()(0, 0) - (2 * x(0) * t + 3)) < 1e-27);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 1);
}

// -0 and +0 compare equal, but log tells them apart: a point that differs only in the sign of a zero
// is a different point.
BOOST_AUTO_TEST_CASE(a_zero_of_the_other_sign_is_a_new_point)
{
    const double pi = std::acos(-1.0);
    auto slp = SLP(LogSystem());
    Vec<complex_dbl> x(1);

    x(0) = complex_dbl(-1.0, 0.0);
    slp.SetVariableValues(x);
    BOOST_CHECK_CLOSE(slp.GetFuncVals<complex_dbl>()(0).imag(), pi, 1e-12);

    x(0) = complex_dbl(-1.0, -0.0);
    slp.SetVariableValues(x);
    BOOST_CHECK_CLOSE(slp.GetFuncVals<complex_dbl>()(0).imag(), -pi, 1e-12);
}

BOOST_AUTO_TEST_CASE(a_zero_of_the_other_sign_is_a_new_point_mp)
{
    bertini::DefaultPrecision(30);
    const double pi = std::acos(-1.0);
    auto slp = SLP(LogSystem());
    Vec<complex_mp> x(1);

    x(0) = complex_mp(-1, 0);
    slp.SetVariableValues(x);
    BOOST_CHECK_CLOSE(static_cast<double>(slp.GetFuncVals<complex_mp>()(0).imag()), pi, 1e-12);

    x(0) = complex_mp(-1, 0);
    mpfr_neg(mpc_imagref(x(0).backend().data()), mpc_imagref(x(0).backend().data()), MPFR_RNDN);   // -0
    BOOST_REQUIRE(mpfr_signbit(mpc_imagref(x(0).backend().data())));
    slp.SetVariableValues(x);
    BOOST_CHECK_CLOSE(static_cast<double>(slp.GetFuncVals<complex_mp>()(0).imag()), -pi, 1e-12);
}

// The same value at a higher precision is a new point: the outputs computed at the lower precision,
// padded, are not the outputs at the higher one.  The tolerance is far below the first precision.
BOOST_AUTO_TEST_CASE(a_change_of_precision_is_evaluated_afresh)
{
    auto slp = SLP(ThirdSystem());

    bertini::DefaultPrecision(20);
    Vec<complex_mp> x20(1);
    x20(0) = complex_mp(1);
    slp.SetVariableValues(x20);
    (void)slp.GetFuncVals<complex_mp>();
    const auto after_first = slp.NumEvaluations();

    bertini::DefaultPrecision(60);
    Vec<complex_mp> x60(1);
    x60(0) = complex_mp(1);
    slp.SetVariableValues(x60);
    auto f = slp.GetFuncVals<complex_mp>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 1);
    BOOST_CHECK(abs(f(0) - complex_mp(1) / 3) < 1e-55);
}

// The double and the multiprecision banks are separate, so are their outputs' freshness: evaluating in
// one number type says nothing about the other.
BOOST_AUTO_TEST_CASE(double_and_multiple_precision_are_current_separately)
{
    bertini::DefaultPrecision(30);
    auto slp = SLP(ThirdSystem());

    Vec<complex_mp> x_mp(1);
    x_mp(0) = complex_mp(2);
    slp.SetVariableValues(x_mp);
    (void)slp.GetFuncVals<complex_mp>();

    Vec<complex_dbl> x_dbl(1);
    x_dbl(0) = complex_dbl(5);
    slp.SetVariableValues(x_dbl);
    BOOST_CHECK_CLOSE(slp.GetFuncVals<complex_dbl>()(0).real(), 5.0 / 3, 1e-12);
    const auto after_double = slp.NumEvaluations();

    // back to the multiprecision point: its outputs are still the ones for 2
    slp.SetVariableValues(x_mp);
    BOOST_CHECK(abs(slp.GetFuncVals<complex_mp>()(0) - complex_mp(2) / 3) < 1e-27);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_double);

    // and a new multiprecision point is evaluated
    x_mp(0) = complex_mp(5);
    slp.SetVariableValues(x_mp);
    BOOST_CHECK(abs(slp.GetFuncVals<complex_mp>()(0) - complex_mp(5) / 3) < 1e-27);
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_double + 1);
}

// A NaN is never identical to anything, so a point holding one is always evaluated.
BOOST_AUTO_TEST_CASE(a_nan_input_is_always_evaluated)
{
    bertini::DefaultPrecision(30);
    auto slp = SLP(ThirdSystem());
    Vec<complex_mp> x(1);
    x(0) = complex_mp(1);
    mpfr_set_nan(mpc_realref(x(0).backend().data()));

    slp.SetVariableValues(x);
    (void)slp.GetFuncVals<complex_mp>();
    const auto after_first = slp.NumEvaluations();

    slp.SetVariableValues(x);
    (void)slp.GetFuncVals<complex_mp>();
    BOOST_CHECK_EQUAL(slp.NumEvaluations(), after_first + 1);
}

BOOST_AUTO_TEST_SUITE_END() // SLP_evaluates_once_per_point

} // namespace slp_test_tests
