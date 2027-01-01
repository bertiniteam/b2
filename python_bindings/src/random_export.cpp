#include "random_export.hpp"
#include "bertini2/random.hpp"
#include "bertini2/num_traits.hpp"
#include "bertini2/eigen_extensions.hpp"
#include "bertini2/linalg/cayley_orthonormal.hpp"
#include "bertini2/function_tree/symbols/number.hpp"

#include <map>
#include <optional>
#include <string>


namespace bertini{
namespace python{

    // a RandomState pickles as its versioned text, so an unpickle of another version is refused
    struct RandomStateTextPickle : boost::python::pickle_suite
    {
        static boost::python::tuple getinitargs(bertini::RandomState const&)
        {
            return boost::python::make_tuple();
        }

        static boost::python::object getstate(bertini::RandomState const& state)
        {
            return boost::python::str(state.ToText());
        }

        static void setstate(bertini::RandomState& state, boost::python::object text)
        {
            state = bertini::RandomState::FromText(boost::python::extract<std::string>(text)());
        }
    };

    // a RandomState's counts, as a dict from digest to count
    boost::python::dict TimesAskedAsDict(bertini::RandomState const& state)
    {
        boost::python::dict counts;
        for (auto const& [digest, count] : state.times_asked)
            counts[digest] = count;
        return counts;
    }

    // set a RandomState's counts from a dict from digest to count
    void SetTimesAskedFromDict(bertini::RandomState& state, boost::python::dict const& counts)
    {
        std::map<std::string, std::uint64_t> times_asked;
        boost::python::list const items = counts.items();
        for (boost::python::ssize_t ii = 0; ii < boost::python::len(items); ++ii)
            times_asked[boost::python::extract<std::string>(items[ii][0])()] =
                boost::python::extract<std::uint64_t>(items[ii][1])();
        state.times_asked = std::move(times_asked);
    }

    // a ScopedSolveSeed as a context manager: the scope begins at __enter__ and ends at __exit__
    struct ScopedSolveSeedForPython
    {
        unsigned long seed;                             // the seed solves run under inside it
        std::optional<bertini::ScopedSolveSeed> scope;  // the scope, while it lives

        explicit ScopedSolveSeedForPython(unsigned long s) : seed(s) {}
        void Enter() { scope.emplace(seed); }
        bool Exit(boost::python::object, boost::python::object, boost::python::object)
        {
            scope.reset();
            return false;   // an exception raised inside is raised on
        }
    };


void ExportRandom(){

    scope current_scope;
    std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
    new_submodule_name.append(".random");
    object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
    current_scope.attr("random") = new_submodule;
    scope new_submodule_scope = new_submodule;



    def("complex_in_minus_one_to_one", bertini::multiprecision::rand,"Make a random complex number uniformly distributed in [-1,1]x[-1,1], in the current default precision");
    def("complex_unit", bertini::multiprecision::rand_unit,"Make a random complex number of magnitude 1, in the current default precision");

    complex_mp (*RandRealNoArgs)() = &bertini::multiprecision::RandomReal;
    def("real_as_complex", RandRealNoArgs, "Make a random real number in [-1,1], as a complex number with imaginary part 0, in the current default precision");

    complex_mp (*RandComplexBM)() = &bertini::multiprecision::RandomComplexBoundedModulus;
    def("complex_bounded_modulus", RandComplexBM, "Make a random complex number of bounded modulus (box-uniform in [-1,1]x[-1,1], magnitude at most sqrt(2), away from 0 -- the Bertini coefficient draw), in the current default precision");

    complex_mp (*RandRealBM)() = &bertini::multiprecision::RandomRealBoundedModulus;
    def("real_bounded_modulus", RandRealBM, "Make a random real number of bounded modulus (box-uniform in [-1,1]), as a complex number with imaginary part 0, in the current default precision");

    def("real_unit", +[]() { return complex_mp(bertini::RandomUnit<bertini::real_mp>()); },
        "Make a random real number of unit modulus (i.e. +1 or -1), as a complex number with imaginary part 0, in the current default precision");

    // --- friendly factories (issue #294): make a random real / complex / vector directly ---
    // Continuous bounded-modulus draws (away from 0 and infinity -- the Bertini genericity draw),
    // so a random projection / linear functional is generic and changes with set_random_seed.
    def("random_real",
        +[]() -> bertini::real_mp { return bertini::multiprecision::RandomRealBoundedModulus().real(); },
        "Make a random real number (real_mp) of bounded modulus (box-uniform in [-1,1], away from 0), at the current default precision.  Reproducible via set_random_seed.");

    def("random_complex",
        +[]() -> complex_mp { return bertini::multiprecision::RandomComplexBoundedModulus(); },
        "Make a random complex number (complex_mp) of bounded modulus (away from 0 and infinity), at the current default precision.  Reproducible via set_random_seed.");

    def("random_vector",
        +[](unsigned size, bool real) -> object {
            if (real) {
                bertini::Vec<bertini::real_mp> v(size);
                for (unsigned i = 0; i < size; ++i)
                    v(i) = bertini::multiprecision::RandomRealBoundedModulus().real();
                return object(v);
            }
            bertini::Vec<complex_mp> v(size);
            for (unsigned i = 0; i < size; ++i)
                v(i) = bertini::multiprecision::RandomComplexBoundedModulus();
            return object(v);
        },
        (arg("size"), arg("real") = false),
        "A random length-`size` vector of bounded-modulus numbers -- real_mp when real=True, else complex_mp -- at the current default precision.  The natural random projection / linear-functional coefficient vector (generic and seed-reproducible).");

    def("conjugate_orthonormal_matrix",
        +[](unsigned rows, unsigned cols, bool real) -> bertini::Mat<complex_mp> {
            if (real) {
                bertini::Mat<bertini::real_mp> M = bertini::RandomConjugateOrthonormalMatrix<bertini::real_mp>(rows, cols);
                return M.unaryExpr([](bertini::real_mp const& r){ return complex_mp(r); });
            }
            return bertini::RandomConjugateOrthonormalMatrix<complex_mp>(rows, cols);
        },
        (arg("rows"), arg("cols"), arg("real")=false),
        "A rows x cols random conjugate-orthonormal matrix (its rows orthonormal -- QR-factored from a square matrix of units, then truncated; perfectly conditioned), at the current default precision.  real=True yields a real orthogonal matrix (entries with zero imaginary part).  Returns a complex_mp matrix.");

    // #670: a random orthogonal or unitary matrix with exact rational entries (the Cayley transform),
    // rounded to the default precision or handed out exact, as Rational nodes.  bertini.random.orthonormal
    // wraps it and documents it.
    def("_orthonormal",
        +[](unsigned n, bool real, bool symbolic) -> object {
            auto const Q = bertini::linalg::RandomCayleyOrthonormal(n, real);
            if (symbolic)
            {
                boost::python::list rows;
                for (unsigned i = 0; i < n; ++i)
                {
                    boost::python::list row;
                    for (unsigned j = 0; j < n; ++j)
                    {
                        auto const& q = Q[static_cast<size_t>(i) * n + j];
                        row.append(bertini::node::Rational::Make(q.real, q.imag));
                    }
                    rows.append(row);
                }
                return rows;
            }
            if (real)
                return object(bertini::linalg::RoundCayleyOrthonormal<bertini::real_mp>(Q, n));
            return object(bertini::linalg::RoundCayleyOrthonormal<complex_mp>(Q, n));
        },
        (arg("n"), arg("real") = true, arg("symbolic") = false),
        "A random n x n orthogonal (real) or unitary matrix with exact rational entries; see bertini.random.orthonormal.");

    def("set_random_seed",
        +[](object seed) -> unsigned long {
            if (seed.is_none())
                return bertini::SetGlobalSeedFromEntropy();
            unsigned long const s = extract<unsigned long>(seed);
            bertini::SetGlobalSeed(s);
            return s;
        },
        boost::python::arg("seed") = object(),
        "Set the global RNG seed, and return it.  Every non-negative integer is a seed, 0 "
        "included, as in numpy and Python's random; set_random_seed() or set_random_seed(None) "
        "draws one from entropy, and the returned value reproduces the run.  Call before "
        "constructing any homotopy or solver to get reproducible results.  (In a classic Bertini "
        "input file, randomseed: 0 instead means draw from entropy, as in Bertini 1.)");
    def("get_random_seed", &bertini::GetGlobalSeed,
        "Return the global RNG seed in effect.  If none has been set, draws one from entropy "
        "on the first call and keeps it.");
    def("_seed_for_a_solve", &bertini::SeedForASolve,
        (arg("digest_of_what_is_asked"), arg("digest_of_what_is_counted")),
        "The seed a solve runs under, from the master seed, the digest of what it is asked, and how many times "
        "this process has asked for the second digest since the master seed was set; and count this asking.  "
        "bertini.solve uses it before it builds its solver.");
    class_<ScopedSolveSeedForPython, boost::noncopyable>("_ScopedSolveSeed",
        "A context manager: inside it, solves run under exactly the seed it was given and derive none, and "
        "afterwards the master seed, the counts and the thread's draw stream are as they were.  It holds for "
        "the whole process.",
        init<unsigned long>(arg("seed")))
        .def("__enter__", +[](object self) -> object { extract<ScopedSolveSeedForPython&>(self)().Enter(); return self; })
        .def("__exit__", &ScopedSolveSeedForPython::Exit);
    using bertini::records::DrawStream;
    class_<DrawStream>("DrawStream",
        "A b2rand/1 draw stream at a position: the source of every random draw.  Compared with ==; "
        "written and read as one line of text.",
        init<>())
        .def("to_text", &DrawStream::ToText, "The stream as one line of text, which from_text reads back.")
        .def("from_text", &DrawStream::FromText, arg("text"),
             "The stream a to_text line describes.  Raises ValueError if the text is not such a line.")
        .staticmethod("from_text")
        .def(self == self)
        .def(self != self);

    class_<bertini::RandomState>("RandomState",
        "The random state of a thread: everything its next draws depend on.  get_random_state() "
        "returns the calling thread's, and set_random_state(state) returns the thread to one, so "
        "the draws after setting a state are the draws that followed getting it -- a computation "
        "written out between its stages continues with the numbers an uninterrupted run would "
        "have drawn.  Per-path and per-worker streams are reseeded from the seed at each use, so "
        "they are not part of it.  Pickles as its to_text() text.",
        init<>())
        .def_readwrite("global_seed", &bertini::RandomState::global_seed, "The global seed.")
        .def_readwrite("seed_chosen", &bertini::RandomState::seed_chosen,
                       "Whether a global seed has been chosen yet.")
        .add_property("times_asked", &TimesAskedAsDict, &SetTimesAskedFromDict,
                      "How many times this process has asked for each solve since the master seed was set, "
                      "as a dict from the digest a solve is counted by to its count.")
        .def_readwrite("draw_stream", &bertini::RandomState::draw_stream,
                       "The thread's draw stream, the source of every draw.")
        .def("to_text", &bertini::RandomState::ToText,
             "The state as versioned plaintext, lines beginning b2randstate/1, which from_text reads back.")
        .def("from_text", &bertini::RandomState::FromText, arg("text"),
             "The state a to_text text describes.  Raises ValueError if the text is not such a text, "
             "of this version.")
        .staticmethod("from_text")
        .def(self == self)
        .def(self != self)
        .def_pickle(RandomStateTextPickle());

    def("get_random_state", &bertini::GetRandomState,
        "Return the calling thread's random state, a RandomState.");
    def("set_random_state", &bertini::SetRandomState, arg("state"),
        "Set the calling thread's random state, so its next draws are the ones that followed "
        "getting state.");
}







} //namespace python
} // namespace bertini
