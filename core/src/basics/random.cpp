//This file is part of Bertini 2.
//
//random.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//random.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with random.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file random.cpp

\brief stuff to make random numbers in bertini2
*/

#include "bertini2/random.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/records/derive.hpp"

#include <algorithm>
#include <random>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>

namespace bertini {

namespace {

inline uint64_t splitmix64(uint64_t x)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// The global seed, and whether one has been chosen.  Every value is a seed, 0 included, so
// "not chosen yet" is its own flag; the mutex only guards the one-time entropy draw.
std::atomic<unsigned long> g_global_seed{0};
std::atomic<bool> g_global_seed_chosen{false};
std::mutex g_global_seed_mutex;

unsigned long EntropySeed()
{
    std::random_device rd;
    return static_cast<unsigned long>(rd());
}

// Domain tags for stream derivation.  Distinct domains (and distinct indices within a domain)
// produce distinct engine states, so no two streams ever coincide and no path/worker stream can
// reproduce the setup stream.  (Setup = the stream that generates gamma / start coefficients / patch.)
constexpr uint64_t kDomainSetup   = 0x5e7400000000ULL;  // "setup"   -- SetGlobalSeed
constexpr uint64_t kDomainPath    = 0x9a7400000000ULL;  // "path"    -- per-path tracking streams
constexpr uint64_t kDomainEndgame = 0xe9d9a3e00000ULL;  // "endgame" -- per-path endgame streams
constexpr uint64_t kDomainWorker  = 0x107ce000000ULL;   // "worker"  -- per-rank child seeds (MPI)
constexpr uint64_t kDomainSolve   = 0x501e000000000ULL; // "solve"   -- the seeds of solves (SeedForASolve)

// How many times this process has asked for each solve since the master seed was set, by the
// digest SeedForASolve counts it by.  Reset by SetGlobalSeed.
std::map<std::string, std::uint64_t> g_times_asked;
std::mutex g_times_asked_mutex;

// Whether a ScopedSolveSeed lives.
std::atomic<bool> g_is_a_scoped_solve_seed_alive{false};

// The first eight bytes of the SHA-256 of a text, as a big-endian integer: the same on every platform.
uint64_t FirstEightBytesOfTheDigest(std::string const& text)
{
    auto const digest = detail::Sha256(text);
    uint64_t value = 0;
    for (int ii = 0; ii < 8; ++ii)
        value = (value << 8) | static_cast<uint64_t>(digest.bytes[ii]);
    return value;
}

bool HasWhiteSpace(std::string const& text)
{
    return std::any_of(text.begin(), text.end(), [](unsigned char c){ return std::isspace(c) != 0; });
}

} // anon namespace

unsigned long GetGlobalSeed()
{
    if (g_global_seed_chosen.load(std::memory_order_acquire))
        return g_global_seed.load(std::memory_order_relaxed);

    // never set: choose one from entropy, once, however many threads ask at the same time
    std::lock_guard<std::mutex> lock(g_global_seed_mutex);
    if (!g_global_seed_chosen.load(std::memory_order_relaxed))
    {
        g_global_seed.store(EntropySeed(), std::memory_order_relaxed);
        g_global_seed_chosen.store(true, std::memory_order_release);
    }
    return g_global_seed.load(std::memory_order_relaxed);
}

unsigned long SetGlobalSeedFromEntropy()
{
    unsigned long const seed = EntropySeed();
    SetGlobalSeed(seed);
    return seed;
}

unsigned long ApplyClassicRandomSeed(unsigned long randomseed)
{
    if (randomseed == 0)
        return SetGlobalSeedFromEntropy();
    SetGlobalSeed(randomseed);
    return randomseed;
}

void SetGlobalSeed(unsigned long seed)
{
    g_global_seed.store(seed, std::memory_order_relaxed);
    g_global_seed_chosen.store(true, std::memory_order_release);
    {
        std::lock_guard<std::mutex> lock(g_times_asked_mutex);
        g_times_asked.clear();   // the counts are since the master seed was set
    }
    // the setup stream: domain = setup, index = 0.  Path/worker streams use other domains, so none
    // of them can ever reproduce this stream (the old ReseedThisThread(0) == SetGlobalSeed collision).
    // The pinned stream (b2rand/1, ADR-0044) is the source of every draw.
    records::ThreadDrawStream().Reseed(static_cast<uint64_t>(seed), kDomainSetup, 0);
}

void ReseedThisThread(uint64_t stream_key)
{
    // per-path / per-thread stream: domain = path, index = stream_key.  Deterministic from the global
    // seed and distinct for every stream_key (and distinct from the setup stream).
    records::ThreadDrawStream().Reseed(static_cast<uint64_t>(GetGlobalSeed()), kDomainPath, stream_key);
}

void ReseedThisThreadForTheEndgame(uint64_t stream_key)
{
    // per-path endgame stream: domain = endgame, index = stream_key.  Its own domain keeps it apart
    // from the path's tracking stream of the same key.
    records::ThreadDrawStream().Reseed(static_cast<uint64_t>(GetGlobalSeed()), kDomainEndgame, stream_key);
}

// Derive a distinct, deterministic child seed for a worker rank, from the master seed.  The manager
// computes these and hands one to each worker, which then calls SetGlobalSeed(child) -- so every
// process has its own non-overlapping deterministic stream, all reproducible from the one user seed.
unsigned long DerivedWorkerSeed(uint64_t worker_index)
{
    uint64_t s = static_cast<uint64_t>(GetGlobalSeed());
    uint64_t h = splitmix64(s ^ kDomainWorker ^ splitmix64(worker_index));
    if (h == 0) h = 1; // classic input reads randomseed 0 as "draw from entropy"; never hand out 0
    return static_cast<unsigned long>(h);
}

unsigned long SeedForASolve(std::string const& digest_of_what_is_asked,
                            std::string const& digest_of_what_is_counted)
{
    if (digest_of_what_is_counted.empty() || HasWhiteSpace(digest_of_what_is_counted))
        throw InvalidArgument("SeedForASolve counts a solve by a digest, which is written in the random state's text "
                              "and so is not empty and has no white space; it was given \""
                              + digest_of_what_is_counted + "\"");

    uint64_t times_asked_before;
    {
        std::lock_guard<std::mutex> lock(g_times_asked_mutex);
        times_asked_before = g_times_asked[digest_of_what_is_counted]++;
    }

    // (master, what is asked, how many times it was asked before) -> seed, by pure integer
    // arithmetic (splitmix64), the same on every platform and independent of the threads'
    // streams.  Masked to 32 bits so it is the same on LP64 and LLP64 (Windows) platforms.
    uint64_t const master = static_cast<uint64_t>(GetGlobalSeed());
    uint64_t const asked = FirstEightBytesOfTheDigest(digest_of_what_is_asked);
    uint64_t const h = splitmix64(master ^ kDomainSolve ^ splitmix64(asked ^ splitmix64(times_asked_before)));
    unsigned long s = static_cast<unsigned long>(h & 0xFFFFFFFFull);
    if (s == 0) s = static_cast<unsigned long>(h >> 32);   // deterministic nonzero fallback
    if (s == 0) s = 1;                                     // so a recorded seed replays through a classic
                                                           // input file, where randomseed 0 means entropy
    return s;
}


struct ScopedSolveSeed::StateBefore
{
    RandomState state;               ///< The calling thread's random state before the scope.
    bool was_a_scope_alive = false;  ///< Whether a scope lived before this one.
};

ScopedSolveSeed::ScopedSolveSeed(unsigned long seed)
    : before_(std::make_unique<StateBefore>())
{
    before_->state = GetRandomState();
    before_->was_a_scope_alive = g_is_a_scoped_solve_seed_alive.load(std::memory_order_acquire);
    SetGlobalSeed(seed);
    g_is_a_scoped_solve_seed_alive.store(true, std::memory_order_release);
}

ScopedSolveSeed::~ScopedSolveSeed()
{
    SetRandomState(before_->state);
    g_is_a_scoped_solve_seed_alive.store(before_->was_a_scope_alive, std::memory_order_release);
}

bool IsAScopedSolveSeedAlive()
{
    return g_is_a_scoped_solve_seed_alive.load(std::memory_order_acquire);
}


namespace {

constexpr char RandomStateVersion[] = "b2randstate/1";

// the rest of `line` after `label` and one space, or false if the line is not labelled so
bool AfterLabel(std::string const& line, std::string const& label, std::string& rest)
{
    if (line.compare(0, label.size() + 1, label + ' ') != 0)
        return false;
    rest = line.substr(label.size() + 1);
    return true;
}

} // anon namespace

std::string RandomState::ToText() const
{
    std::ostringstream out;
    out << RandomStateVersion << '\n'
        << "global_seed " << global_seed << '\n'
        << "seed_chosen " << (seed_chosen ? 1 : 0) << '\n'
        << "times_asked " << times_asked.size() << '\n';
    for (auto const& [digest, count] : times_asked)
        out << digest << ' ' << count << '\n';
    out << "draw_stream " << draw_stream.ToText() << '\n';
    return out.str();
}

RandomState RandomState::FromText(std::string const& text)
{
    auto refuse = [](std::string const& why) {
        throw ParseError(std::string("not a ") + RandomStateVersion
                                    + " random state: " + why);
    };
    std::istringstream in(text);
    std::string line, rest;
    if (!std::getline(in, line) || line != RandomStateVersion)
        refuse("the first line is \"" + line + "\"");

    RandomState state;
    int chosen;
    if (!std::getline(in, line) || !AfterLabel(line, "global_seed", rest)
        || !(std::istringstream(rest) >> state.global_seed))
        refuse("expected the line \"global_seed <number>\", read \"" + line + "\"");
    if (!std::getline(in, line) || !AfterLabel(line, "seed_chosen", rest)
        || !(std::istringstream(rest) >> chosen) || (chosen != 0 && chosen != 1))
        refuse("expected the line \"seed_chosen <0 or 1>\", read \"" + line + "\"");
    state.seed_chosen = (chosen == 1);
    std::size_t num_counts;
    if (!std::getline(in, line) || !AfterLabel(line, "times_asked", rest)
        || !(std::istringstream(rest) >> num_counts))
        refuse("expected the line \"times_asked <how many digests follow>\", read \"" + line + "\"");
    for (std::size_t ii = 0; ii < num_counts; ++ii)
    {
        std::string digest, extra;
        std::uint64_t count;
        if (!std::getline(in, line))
            refuse("expected " + std::to_string(num_counts) + " lines \"<digest> <count>\" after times_asked, "
                   "and the text ended after " + std::to_string(ii));
        std::istringstream entry(line);
        if (!(entry >> digest >> count) || (entry >> extra) || state.times_asked.count(digest) != 0)
            refuse("expected a line \"<digest> <count>\" with a digest not listed before, read \"" + line + "\"");
        state.times_asked[digest] = count;
    }

    if (!std::getline(in, line) || !AfterLabel(line, "draw_stream", rest))
        refuse("expected the line \"draw_stream ...\", read \"" + line + "\"");
    try
    {
        state.draw_stream = records::DrawStream::FromText(rest);
    }
    catch (ParseError const& e)
    {
        refuse(e.what());
    }

    if (std::getline(in, line) && !line.empty())
        refuse("unexpected text after the draw_stream line: \"" + line + "\"");
    return state;
}

bool RandomState::operator==(RandomState const& other) const
{
    return global_seed == other.global_seed && seed_chosen == other.seed_chosen
           && times_asked == other.times_asked && draw_stream == other.draw_stream;
}

RandomState GetRandomState()
{
    RandomState state;
    state.global_seed = g_global_seed.load(std::memory_order_relaxed);
    state.seed_chosen = g_global_seed_chosen.load(std::memory_order_acquire);
    {
        std::lock_guard<std::mutex> lock(g_times_asked_mutex);
        state.times_asked = g_times_asked;
    }
    state.draw_stream = records::ThreadDrawStream();
    return state;
}

void SetRandomState(RandomState const& state)
{
    g_global_seed.store(state.global_seed, std::memory_order_relaxed);
    g_global_seed_chosen.store(state.seed_chosen, std::memory_order_release);
    {
        std::lock_guard<std::mutex> lock(g_times_asked_mutex);
        g_times_asked = state.times_asked;
    }
    records::ThreadDrawStream() = state.draw_stream;
}



    real_mp RandomMp()
    {
        // ThreadPrecision (thread-local) rather than DefaultPrecision (global):
        // random numbers are generated during tracking, which may run on a
        // std::thread worker whose precision differs from the global default.
        return RandomMp(bertini::ThreadPrecision());
    }

    real_mp RandomMp(unsigned num_digits)
    {

        real_mp a;
        if (num_digits<=50)
            a = RandomMp<50>();
        else if (num_digits<=100)
            a = RandomMp<100>();
        else if (num_digits<=200)
            a = RandomMp<200>();
        else if (num_digits<=400)
            a = RandomMp<400>();
        else if (num_digits<=800)
            a = RandomMp<800>();
        else if (num_digits<=1600)
            a = RandomMp<1600>();
        else if (num_digits<=3200)
            a = RandomMp<3200>();
        else if (num_digits<=6400)
            a = RandomMp<6400>();
        else if (num_digits<=8000)
            a = RandomMp<8000>();
        else if (num_digits<=10000)
            a = RandomMp<10000>();
        else if (num_digits<=12000)
            a = RandomMp<12000>();
        else if (num_digits<=14000)
            a = RandomMp<14000>();
        else if (num_digits<=16000)
            a = RandomMp<16000>();
        else if (num_digits<=18000)
            a = RandomMp<18000>();
        else if (num_digits<=20000)
            a = RandomMp<20000>();
        else if (num_digits<=40000)
            a = RandomMp<40000>();
        else
            throw NotSupported("requesting random long number of digits -- higher than 40000.  this throw can be remedied by adding more cases to the generating function RandomMp in random.cpp.  If you have a better solution to this problem, please write the authors of this software.");
        a.precision(num_digits);
        return a;
    }


    void RandomMpAssign(real_mp & a, unsigned num_digits)
    {


        real_mp temp;
        temp = RandomMp(num_digits);
        a = std::move(temp);
    }




    real_mp RandomMp(const real_mp & a, const real_mp & b)
    {
        // see RandomMp() above for why ThreadPrecision rather than DefaultPrecision
        return RandomMp(a,b,bertini::ThreadPrecision());
    }

    real_mp RandomMp(const real_mp & a, const real_mp & b, unsigned num_digits)
    {

        real_mp result;
        if (num_digits<=50)
            result = RandomMp<50>(a,b);
        else if (num_digits<=100)
            result = RandomMp<100>(a,b);
        else if (num_digits<=200)
            result = RandomMp<200>(a,b);
        else if (num_digits<=400)
            result = RandomMp<400>(a,b);
        else if (num_digits<=800)
            result = RandomMp<800>(a,b);
        else if (num_digits<=1600)
            result = RandomMp<1600>(a,b);
        else if (num_digits<=3200)
            result = RandomMp<3200>(a,b);
        else if (num_digits<=6400)
            result = RandomMp<6400>(a,b);
        else if (num_digits<=8000)
            result = RandomMp<8000>(a,b);
        else if (num_digits<=10000)
            result = RandomMp<10000>(a,b);
        else if (num_digits<=12000)
            result = RandomMp<12000>(a,b);
        else if (num_digits<=14000)
            result = RandomMp<14000>(a,b);
        else if (num_digits<=16000)
            result = RandomMp<16000>(a,b);
        else if (num_digits<=18000)
            result = RandomMp<18000>(a,b);
        else if (num_digits<=20000)
            result = RandomMp<20000>(a,b);
        else if (num_digits<=40000)
            result = RandomMp<40000>(a,b);
        else
            throw NotSupported("requesting random long number of digits -- higher than 40000.  this throw can be remedied by adding more cases to the generating function RandomMp in random.cpp.  If you have a better solution to this problem, please write the authors of this software.");
        result.precision(num_digits);
        return result;
    }









} // namespace bertini
