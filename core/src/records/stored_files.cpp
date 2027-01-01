//This file is part of Bertini 2.
//
//stored_files.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//stored_files.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with stored_files.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file stored_files.cpp

\brief Reading a records file while other writers move files into place (#596).  Its own
translation unit, so that <windows.h> and its macros reach nothing else.
*/

#include "stored_files.hpp"

#include <algorithm>
#include <cerrno>
#include <fstream>
#include <sstream>
#include <system_error>
#include <thread>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace bertini {
namespace records {

#ifdef _WIN32

namespace {

    // Closes a Windows handle on every way out.
    struct HandleCloser
    {
        HANDLE handle;
        ~HandleCloser() { ::CloseHandle(handle); }
    };

    // An open refused because another handle holds the file, for a moment.  ERROR_ACCESS_DENIED
    // also comes for a file whose deletion is pending, which ends with the file gone.
    bool HeldByAnother(DWORD error)
    {
        return error == ERROR_SHARING_VIOLATION || error == ERROR_LOCK_VIOLATION
            || error == ERROR_ACCESS_DENIED;
    }

} // unnamed namespace

std::string ReadStoredFile(std::filesystem::path const& path)
{
    // FILE_SHARE_DELETE is the point (#596): a writer storing the same definition renames its
    // own copy onto this name, and for a moment after the name appears the handle it renamed
    // through, opened for DELETE, is still open.  An open that does not share delete is refused
    // in that moment, and std::ifstream's does not.  A definition never changes once in place,
    // so letting it be renamed or deleted under the reader loses nothing.
    auto const deadline = std::chrono::steady_clock::now() + kHeldFileRetryWindow;
    auto pause = std::chrono::milliseconds(1);
    HANDLE handle;
    while ((handle = ::CreateFileW(path.c_str(), GENERIC_READ,
                                   FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                                   nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr))
           == INVALID_HANDLE_VALUE)
    {
        auto const error = ::GetLastError();
        if (!HeldByAnother(error) || std::chrono::steady_clock::now() >= deadline)
            throw std::filesystem::filesystem_error(
                "RecordsDirectory: cannot read the definition", path,
                std::error_code(static_cast<int>(error), std::system_category()));
        std::this_thread::sleep_for(pause);
        pause = std::min(pause * 2, std::chrono::milliseconds(100));
    }
    HandleCloser const closer{handle};
    std::string contents;
    char buffer[65536];
    for (;;)
    {
        DWORD got = 0;
        if (!::ReadFile(handle, buffer, sizeof buffer, &got, nullptr))
            throw std::filesystem::filesystem_error(
                "RecordsDirectory: cannot read the definition", path,
                std::error_code(static_cast<int>(::GetLastError()), std::system_category()));
        if (got == 0)
            return contents;
        contents.append(buffer, got);
    }
}

#else

std::string ReadStoredFile(std::filesystem::path const& path)
{
    // POSIX: an open file can be renamed or removed under its reader, so nothing here waits
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::filesystem::filesystem_error(
            "RecordsDirectory: cannot read the definition", path,
            std::error_code(errno, std::generic_category()));
    std::ostringstream contents;
    contents << in.rdbuf();
    if (in.bad())
        throw std::filesystem::filesystem_error(
            "RecordsDirectory: cannot read the definition", path,
            std::make_error_code(std::errc::io_error));
    return contents.str();
}

#endif

} // namespace records
} // namespace bertini
