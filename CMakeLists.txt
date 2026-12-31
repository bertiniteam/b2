cmake_minimum_required(VERSION 3.22)

set(PROJECT_NAME bertini2)

# The release being worked toward is in the top-level VERSION file.  A build's full version, one
# per commit (5.0.0.dev13+geac889280), comes from tools/b2_version.py: scikit-build-core asks it for
# the wheel's metadata, and cmake/GenerateProducerInfo.cmake asks it at build time for the C++
# (#623, ADR-0101).  Here, only the release's numbers matter, for CMake's own version.
file(STRINGS "${CMAKE_SOURCE_DIR}/VERSION" PROJECT_VERSION_FULL LIMIT_COUNT 1)
string(STRIP "${PROJECT_VERSION_FULL}" PROJECT_VERSION_FULL)

# Keep the complete version under a project-owned name: jrl-cmakemodules'
# project setup clobbers PROJECT_VERSION_FULL (it rewrites it to major.minor),
# so anything downstream must read BERTINI2_FULL_VERSION instead.  It is the VERSION file's
# content, the release line, not the build's per-commit version.
set(BERTINI2_FULL_VERSION "${PROJECT_VERSION_FULL}")

# Strip PEP 440 prerelease suffix for cmake VERSION field
string(REGEX REPLACE "[._]?(dev|a|b|rc)[0-9]+.*$" "" PROJECT_VERSION ${PROJECT_VERSION_FULL})

message(STATUS "Full version: ${BERTINI2_FULL_VERSION}")
message(STATUS "CMake version: ${PROJECT_VERSION}")


set(PROJECT_DESCRIPTION "Implementation of the foundations of Numerical Algebraic Geometry")
set(PROJECT_URL "https://github.com/bertiniteam/b2")
set(PROJECT_USE_CMAKE_EXPORT TRUE)
set(PROJECT_USE_KEYWORD_LINK_LIBRARIES TRUE)
set(PROJECT_CUSTOM_HEADER_EXTENSION "hpp")
set(PROJECT_COMPATIBILITY_VERSION AnyNewerVersion)
# To enable jrl-cmakemodules compatibility with workspace we must define the two
# following lines
set(PROJECT_AUTO_RUN_FINALIZE FALSE)
set(PROJECT_SOURCE_DIR ${CMAKE_CURRENT_LIST_DIR})

# Check if the submodule cmake have been initialized
set(JRL_CMAKE_MODULES "${CMAKE_CURRENT_LIST_DIR}/cmake")
if(EXISTS "${JRL_CMAKE_MODULES}/base.cmake")
  message(STATUS "JRL cmakemodules found in 'cmake/' git submodule")
else()
  find_package(jrl-cmakemodules QUIET CONFIG)
  if(jrl-cmakemodules_FOUND)
    get_property(
      JRL_CMAKE_MODULES
      TARGET jrl-cmakemodules::jrl-cmakemodules
      PROPERTY INTERFACE_INCLUDE_DIRECTORIES)
    message(STATUS "JRL cmakemodules found on system at ${JRL_CMAKE_MODULES}")
  elseif(${CMAKE_VERSION} VERSION_LESS "3.14.0")
    message(
      FATAL_ERROR
        "\nCan't find jrl-cmakemodules. Please either:\n"
        "  - use git submodule: 'git submodule update --init'\n"
        "  - or install https://github.com/jrl-umi3218/jrl-cmakemodules\n"
        "  - or upgrade your CMake version to >= 3.14 to allow automatic fetching\n"
    )
  else()
    message(STATUS "JRL cmakemodules not found. Let's fetch it.")
    include(FetchContent)
    # A tag, never the default branch: without one, every build that fetches (every wheel, and a
    # source build without jrl-cmakemodules installed) compiled against whatever `master` held that
    # day.  The version the CI recipes build eigenpy with (JRL_CMAKEMODULES_VERSION in
    # .github/ci-deps-versions.env, ADR-0121); move the two together.
    FetchContent_Declare(
      "jrl-cmakemodules"
      GIT_REPOSITORY "https://github.com/jrl-umi3218/jrl-cmakemodules.git"
      GIT_TAG "v2.4.0"
      GIT_SHALLOW TRUE)
    FetchContent_MakeAvailable("jrl-cmakemodules")
    FetchContent_GetProperties("jrl-cmakemodules" SOURCE_DIR JRL_CMAKE_MODULES)
  endif()
endif()

function(set_standard_output_directory target)
  set_target_properties(
    ${target}
    PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin
               LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib
               ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib)
endfunction()

# Disable -Werror on Unix for now.
set(CXX_DISABLE_WERROR True)
set(CMAKE_VERBOSE_MAKEFILE True)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ----------------------------------------------------
# --- OPTIONS  ---------------------------------------
# Need to be set before including base.cmake
# ----------------------------------------------------
option(BUILD_PYTHON_BINDINGS "Build Python bindings" ON)
option(INSTALL_DOCUMENTATION "Generate and install the documentation" OFF)
option(SUFFIX_SO_VERSION "Suffix library name with its version" OFF)
option(BUILD_TESTING_SCIPY
       "Build the SciPy tests (scipy should be installed on the machine)" ON)

# ----------------------------------------------------
# --- Policy -----------------------------------------
# CMake Policy setup
# ----------------------------------------------------
# Policy can be removed when cmake_minimum_required is updated.

# We also set CMAKE_POLICY_DEFAULT_CMPXXXX because CMake modules can reset
# policy and redefine some macros like `find_dependency` that will not use our
# policy.

# Use BoostConfig module distributed by boost library instead of using FindBoost
# module distributed by CMake (to remove in 3.30).
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
  set(CMAKE_POLICY_DEFAULT_CMP0167 NEW)
endif()
# install() DESTINATION paths are normalized (to remove in 3.31).
if(POLICY CMP0177)
  cmake_policy(SET CMP0177 NEW)
  set(CMAKE_POLICY_DEFAULT_CMP0177 NEW)
endif()
include("${JRL_CMAKE_MODULES}/base.cmake")
compute_project_args(PROJECT_ARGS LANGUAGES CXX)
project(${PROJECT_NAME} ${PROJECT_ARGS})

option(USE_CCACHE "Use ccache to speed up rebuilds if available" ON)
if(USE_CCACHE)
  find_program(CCACHE_PROGRAM ccache)
  if(CCACHE_PROGRAM)
    set(CMAKE_CXX_COMPILER_LAUNCHER "${CCACHE_PROGRAM}")
    set(CMAKE_C_COMPILER_LAUNCHER   "${CCACHE_PROGRAM}")
    message(STATUS "ccache enabled: ${CCACHE_PROGRAM}")
    # clang-cl: CMake's Windows-Clang platform module prefers clang's gcc-style dependency
    # files, passed through as -clang:-MD -clang:-MT<obj> -clang:-MF<depfile>, and ccache
    # (4.14.1 and later, by design) refuses every /clang: option, so with that form NOTHING is
    # ever cached -- the Windows CI jobs reported 0 of 149 calls cacheable, "Unsupported
    # compiler option", and compiled cold on every run.  ccache does support cl's /showIncludes,
    # so with clang-cl and ccache use that form, exactly as CMake's Windows-MSVC module sets it.
    if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang" AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
      foreach(lang C CXX)
        set(CMAKE_DEPFILE_FLAGS_${lang} "/showIncludes")
        set(CMAKE_${lang}_DEPFILE_FORMAT msvc)
      endforeach()
      message(STATUS "ccache with clang-cl: dependency files via /showIncludes, not -clang:-MD")
    endif()
  endif()
endif()

include("${JRL_CMAKE_MODULES}/boost.cmake")

if(BUILD_PYTHON_BINDINGS)
  include("${JRL_CMAKE_MODULES}/python.cmake")
endif(BUILD_PYTHON_BINDINGS)

include("${JRL_CMAKE_MODULES}/ide.cmake")
include("${JRL_CMAKE_MODULES}/apple.cmake")





if(APPLE)
  option(BUILD_WITH_ACCELERATE_SUPPORT
         "Build EigenPy with the Accelerate support" OFF)
else(APPLE)
  set(BUILD_WITH_ACCELERATE_SUPPORT FALSE)
endif(APPLE)

string(REPLACE "-pedantic" "" CMAKE_CXX_FLAGS ${CMAKE_CXX_FLAGS})

# If needed, fix CMake policy for APPLE systems
apply_default_apple_configuration()
check_minimal_cxx_standard(11 ENFORCE)


if(WIN32)
  set(LINK copy_if_different)
else(WIN32)
  set(LINK create_symlink)
endif(WIN32)

if(BUILD_PYTHON_BINDINGS)
  if(CMAKE_CROSSCOMPILING)
    set(PYTHON_COMPONENTS Interpreter NumPy)
  else()
    set(PYTHON_COMPONENTS Interpreter Development.Module NumPy)
  endif()
  set(PYTHON_EXPORT_DEPENDENCY ON)
  findpython(REQUIRED)

  if(${NUMPY_VERSION} VERSION_LESS "1.16.0")
    set(NUMPY_WITH_BROKEN_UFUNC_SUPPORT TRUE)
  endif()
endif(BUILD_PYTHON_BINDINGS)



if(WIN32)
  if(BUILD_PYTHON_BINDINGS)
    link_directories(${PYTHON_LIBRARY_DIRS})
  endif(BUILD_PYTHON_BINDINGS)

  # # Set default Windows build paths SET(CMAKE_LIBRARY_OUTPUT_DIRECTORY
  # ${PROJECT_BINARY_DIR}/Bin CACHE PATH "Single directory for all libraries")
  # SET(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/Bin CACHE PATH
  # "Single directory for all executables") SET(CMAKE_ARCHIVE_OUTPUT_DIRECTORY
  # ${PROJECT_BINARY_DIR}/Bin CACHE PATH "Sing$le directory for all archives")
endif(WIN32)

# ----------------------------------------------------
# --- DEPENDENCIES -----------------------------------
# ----------------------------------------------------
#add_project_dependency(Eigen3 REQUIRED PKG_CONFIG_REQUIRES "eigen3 >= 3.0.5")

#set_boost_default_options()
#export_boost_default_options()
#find_package(Boost REQUIRED)
#search_for_boost_python(REQUIRED)
#find_package(Python 3.11 REQUIRED COMPONENTS Interpreter Development.Module NumPy)

############################
# the core builds a library and an executable depending on that library
#

#add_library(bertini2 SHARED ${${PROJECT_NAME}_SOURCES}
#                            ${${PROJECT_NAME}_HEADERS})
#add_library(${PROJECT_NAME}::${PROJECT_NAME} ALIAS ${PROJECT_NAME})
#set_standard_output_directory(${PROJECT_NAME})

#set_standard_output_directory(${PROJECT_NAME})

#if(NOT WIN32)
#  target_compile_options(
#    ${PROJECT_NAME} PRIVATE $<$<CXX_COMPILER_ID:MSVC>:-bigobj -MP>
#                            "-Wno-conversion")
#else()
#  target_compile_options(${PROJECT_NAME}
#                         PRIVATE $<$<CXX_COMPILER_ID:MSVC>:-bigobj -MP>)
#  target_compile_definitions(${PROJECT_NAME} PUBLIC "HAVE_SNPRINTF")
#endif()

#target_link_boost_python(${PROJECT_NAME} PUBLIC)

add_subdirectory(core)


###########
# next, in `python_bindings`, build a shared python library, and a pure-python library that wraps around that.
#


if(BUILD_PYTHON_BINDINGS)
    add_subdirectory(python_bindings)
else()
    message(STATUS "skipping the python bindings")
endif()



###########
# finally, the pure-python part of the project.
#

#add_subdirectory(python)
