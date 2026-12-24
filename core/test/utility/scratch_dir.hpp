//This file is part of Bertini 2.
//
//test/utility/scratch_dir.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/utility/scratch_dir.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/utility/scratch_dir.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/utility/scratch_dir.hpp

\brief Where a test writes files: a directory of this process's own, and a working directory that
is given back.
*/

#pragma once

#include <filesystem>

namespace bertini {
namespace test {

/**
\brief This test process's own scratch directory, `<temp>/b2_tests_<pid>`, made on first use.

ctest runs many test processes at once, and a developer may run the suites of two worktrees at
once, so a fixed name under the temp directory is shared by whoever runs at the same time.  Put
anything a test writes under this directory instead.  The shared test main removes it when the
process's tests end (test/utility/test_main.cpp).

\return The directory; it exists.
*/
std::filesystem::path ScratchRoot();

/**
\brief Changes the working directory, and changes it back when it goes out of scope.

The working directory belongs to the whole process: a test that changed it and then failed a
check before changing it back would leave every later test of the process writing elsewhere.
*/
class ScopedCurrentPath
{
public:
    /// Make `directory` the working directory.
    /// \param directory The new working directory; it must exist.
    explicit ScopedCurrentPath(std::filesystem::path const& directory)
        : previous_(std::filesystem::current_path())
    {
        std::filesystem::current_path(directory);
    }

    /// Change back now, before the end of the scope; later calls, and the destructor, do nothing.
    void Restore()
    {
        if (restored_)
            return;
        restored_ = true;
        std::error_code ignored;
        std::filesystem::current_path(previous_, ignored);
    }

    /// The working directory from before, which Restore() returns to.
    /// \return The previous working directory.
    std::filesystem::path const& Previous() const { return previous_; }

    /// Change back, unless Restore() already did.
    ~ScopedCurrentPath() { Restore(); }

    ScopedCurrentPath(ScopedCurrentPath const&) = delete;
    ScopedCurrentPath& operator=(ScopedCurrentPath const&) = delete;

private:
    std::filesystem::path previous_;   ///< The working directory to return to.
    bool restored_ = false;            ///< Whether it has been returned to.
};

} // namespace test
} // namespace bertini
