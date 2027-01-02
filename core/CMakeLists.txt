cmake_minimum_required(VERSION 3.22)
project(bertini2-core)

include(CMakePrintHelpers) # so we can print cmake variable values
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
# set(BUILD_SHARED_LIBS ON)
# set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# In order to find conda, run 'conda activate' and then use 'cmake .. -DCMAKE_PREFIX_PATH=$CONDA_PREFIX' when cmaking

# All source files to be compiled
# We can either explicitly list all files or use glob, we chose to explicitly list files and not to glob
#file(GLOB SOURCES src/*.cpp)

option(ENABLE_UNIT_TESTING "Turn on building and running of unit tests while compiling" OFF)
option(BMP_EXPRESSION_TEMPLATES "Enable Boost.Multiprecision expression templates for mpfr_float, mpfr_complex, mpz_int, mpq_rational" ON)
# Route GMP/MPFR/MPC limb allocation through mimalloc (static, NON-override) for a large
# multiprecision speedup.  OFF = system allocator, no extra dependency, InstallFastAllocator()
# becomes a no-op -- the build-time escape hatch if a platform's CI dislikes mimalloc.
option(BERTINI2_FAST_ALLOC "Use a bundled fast allocator (mimalloc) for multiprecision limb allocation" ON)

find_package(MPI)
option(ENABLE_MPI "Enable MPI parallelism (requires OpenMPI or MPICH; no Boost.MPI needed)" ${MPI_FOUND})

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
  message(STATUS "Build type set to Release by default, since it was not specified.")
endif(NOT CMAKE_BUILD_TYPE)


message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "ENABLE_UNIT_TESTING: ${ENABLE_UNIT_TESTING}")

if(BMP_EXPRESSION_TEMPLATES)
    add_compile_definitions(BMP_EXPRESSION_TEMPLATES=1)
    message(STATUS "BMP expression templates: ON")
else()
    message(STATUS "BMP expression templates: OFF")
endif()

if (WIN32)
    add_compile_options(/bigobj)
    add_compile_options(/EHsc)
    set(CMAKE_BUILD_TYPE Release)
else ()
    add_compile_options(
        # put things for debug compile here
        $<$<CONFIG:Debug>:-g>
        $<$<CONFIG:Debug>:-Wall>

        # and things for release here
        $<$<CONFIG:Release>:-O3>
        # (debug info intentionally omitted from Release: CI strips it from
        # wheels anyway, and -g bloats objects ~3-4x, exhausting disk on
        # constrained build hosts.)
        # using O2 or O3 cuts runtime by over half.
    )
endif ()


list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../cmake")

find_package(GMP REQUIRED)
find_package(MPFR REQUIRED)
find_package(MPC REQUIRED)
# FLINT 3 carries Arb, the ball arithmetic behind b2's interval types (bertiniteam/b2#412).
find_package(FLINT 3.0.0 REQUIRED)

# include_directories(${GMP_INCLUDES})
# include_directories(${MPC_INCLUDES})

# set_boost_default_options()
# export_boost_default_options()

set(_BOOST_REQUIRED_COMPONENTS
    serialization
    unit_test_framework
    filesystem
    graph
    chrono
    regex
    timer
    log
    log_setup
    thread
)

if(ENABLE_MPI AND NOT MPI_FOUND)
    message(FATAL_ERROR "ENABLE_MPI=ON but no MPI installation was found.")
endif()
if(ENABLE_MPI)
    message(STATUS "MPI enabled: ${MPI_CXX_COMPILER}")
endif()

find_package(Boost REQUIRED COMPONENTS ${_BOOST_REQUIRED_COMPONENTS})

# Boost 1.89.0 removed the boost_system library (it's header-only now).
# Re-find with ALL components so Boost_LIBRARIES is not overwritten.
if(Boost_VERSION_STRING VERSION_LESS "1.89.0")
    find_package(Boost REQUIRED COMPONENTS ${_BOOST_REQUIRED_COMPONENTS} system)
endif()

find_package(Eigen3 REQUIRED NO_MODULE)

# This was from a makemodule.am, take the lists and define them in seperate blocks with the variables they already have, then add the variable name to library_headrs
set(endgames_headers
    include/bertini2/endgames/amp_endgame.hpp
    include/bertini2/endgames/base_endgame.hpp
    include/bertini2/endgames/cauchy.hpp
    include/bertini2/endgames/config.hpp
    include/bertini2/endgames/events.hpp
    include/bertini2/endgames/fixed_prec_endgame.hpp
    include/bertini2/endgames/interpolation.hpp
    include/bertini2/endgames/no_endgame.hpp
    include/bertini2/endgames/observers.hpp
    include/bertini2/endgames/powerseries.hpp
    include/bertini2/endgames/prec_base.hpp
)

set(basics_rootinclude_headers
    include/bertini2/have_bertini.hpp
    include/bertini2/mpfr_extensions.hpp
    include/bertini2/mpfr_complex.hpp
    include/bertini2/forbid_mixed_arithmetic.hpp
    include/bertini2/double_extensions.hpp
    include/bertini2/random.hpp
    include/bertini2/flint_version.hpp
    include/bertini2/interval_dbl.hpp
    include/bertini2/interval_mp.hpp
    include/bertini2/num_traits.hpp
    include/bertini2/classic.hpp
    include/bertini2/eigen_extensions.hpp
    include/bertini2/eigen_serialization_addon.hpp
    include/bertini2/logging.hpp
    include/bertini2/endgames.hpp
    include/bertini2/bertini.hpp
)

set(common_headers
    include/bertini2/common/config.hpp
    include/bertini2/common/error.hpp
    include/bertini2/common/numerical_error.hpp
    include/bertini2/common/stream_enum.hpp
)

set(detail_headers
    include/bertini2/detail/configured.hpp
    include/bertini2/detail/events.hpp
    include/bertini2/detail/visitable.hpp
    include/bertini2/detail/visitor.hpp
    include/bertini2/detail/observer.hpp
    include/bertini2/detail/observable.hpp
    include/bertini2/detail/is_template_parameter.hpp
    include/bertini2/detail/enable_permuted_arguments.hpp
    include/bertini2/detail/typelist.hpp
    include/bertini2/detail/sha256.hpp
    include/bertini2/records/config_encoding.hpp
    include/bertini2/records/derive.hpp
    include/bertini2/records/records_directory.hpp
    include/bertini2/records/load_system.hpp
    include/bertini2/records/parameter_homotopy_definition.hpp
    include/bertini2/records/what_each_path_runs_with.hpp
    include/bertini2/records/refinement_recording.hpp
    include/bertini2/records/draw_functions.hpp
    include/bertini2/records/path_metadata_json.hpp
    include/bertini2/records/answers.hpp
)

set(function_tree_headers
    include/bertini2/function_tree.hpp
    include/bertini2/function_tree/node.hpp
    include/bertini2/function_tree/gather.hpp
    include/bertini2/function_tree/forward_declares.hpp
    include/bertini2/function_tree/simplify.hpp
    include/bertini2/function_tree/operators/operator.hpp
    include/bertini2/function_tree/symbols/symbol.hpp
    include/bertini2/function_tree/symbols/variable.hpp
    include/bertini2/function_tree/symbols/differential.hpp
    include/bertini2/function_tree/symbols/special_number.hpp
    include/bertini2/function_tree/symbols/number.hpp
    include/bertini2/function_tree/roots/named_expression.hpp
    include/bertini2/function_tree/operators/arithmetic.hpp
    include/bertini2/function_tree/operators/trig.hpp
)

set(function_tree_headers_rootinclude_HEADERS
    include/bertini2/function_tree.hpp
)

set(settings_headers
    include/bertini2/settings/configIni_parse.hpp
)

set(functiontreeinclude_HEADERS
    include/bertini2/function_tree/node.hpp
    include/bertini2/function_tree/gather.hpp
    include/bertini2/function_tree/factory.hpp
    include/bertini2/function_tree/forward_declares.hpp
    include/bertini2/function_tree/simplify.hpp
    include/bertini2/function_tree/canonical.hpp
    include/bertini2/function_tree/canonical_encoding.hpp
    include/bertini2/function_tree/canonical_decoding.hpp
    include/bertini2/function_tree/reintern.hpp
)

set(functiontree_operators_HEADERS
    include/bertini2/function_tree/operators/operator.hpp
    include/bertini2/function_tree/operators/arithmetic.hpp
    include/bertini2/function_tree/operators/trig.hpp
)

set(functiontree_symbols_HEADERS
    include/bertini2/function_tree/symbols/symbol.hpp
    include/bertini2/function_tree/symbols/variable.hpp
    include/bertini2/function_tree/symbols/differential.hpp
    include/bertini2/function_tree/symbols/special_number.hpp
    include/bertini2/function_tree/symbols/number.hpp
)

set(functiontree_roots_HEADERS
    include/bertini2/function_tree/roots/named_expression.hpp
)

set(io_headers
    include/bertini2/io/classic_writer.hpp
    include/bertini2/io/json_writer.hpp
    include/bertini2/io/file_utilities.hpp
    include/bertini2/io/generators.hpp
    include/bertini2/io/parsing.hpp
    include/bertini2/io/splash.hpp
)

set(io_parsing_headers
    include/bertini2/io/parsing/classic_utilities.hpp
    include/bertini2/io/parsing/function_parsers.hpp
    include/bertini2/io/parsing/function_rules.hpp
    include/bertini2/io/parsing/number_parsers.hpp
    include/bertini2/io/parsing/number_rules.hpp
    include/bertini2/io/parsing/qi_files.hpp
    include/bertini2/io/parsing/settings_parsers.hpp
    include/bertini2/io/parsing/settings_rules.hpp
    include/bertini2/io/parsing/system_parsers.hpp
    include/bertini2/io/parsing/system_rules.hpp
)

set(io_parsing_settings_headers
    include/bertini2/io/parsing/settings_parsers/algorithm.hpp
    include/bertini2/io/parsing/settings_parsers/base.hpp
    include/bertini2/io/parsing/settings_parsers/endgames.hpp
    include/bertini2/io/parsing/settings_parsers/tracking.hpp
)

set(nag_algorithms_headers
    include/bertini2/nag_algorithms/midpath_check.hpp
    include/bertini2/nag_algorithms/newton_refine.hpp
    include/bertini2/nag_algorithms/krawczyk.hpp
    include/bertini2/nag_algorithms/numerical_irreducible_decomposition.hpp
    include/bertini2/nag_algorithms/output.hpp
    include/bertini2/nag_algorithms/path_observers.hpp
    include/bertini2/nag_algorithms/sharpen.hpp
    include/bertini2/nag_algorithms/trace.hpp
    include/bertini2/nag_algorithms/zero_dim_metadata.hpp
    include/bertini2/nag_algorithms/zero_dim_parsed_configs.hpp
    include/bertini2/nag_algorithms/zero_dim_solve.hpp
    include/bertini2/nag_algorithms/solve_as_recorded.hpp
)

set(nag_algorithms_common_headers
    include/bertini2/nag_algorithms/common/algorithm_base.hpp
    include/bertini2/nag_algorithms/common/config.hpp
    include/bertini2/nag_algorithms/common/indices_by_label.hpp
    include/bertini2/nag_algorithms/common/points_in_double.hpp
)

set(nag_datatypes_headers
    include/bertini2/nag_datatypes/numerical_irreducible_decomposition.hpp
    include/bertini2/nag_datatypes/witness_set.hpp
)

set(nag_datatypes_common_headers
    include/bertini2/nag_datatypes/common/policies.hpp
)

set(parallel_headers
    include/bertini2/parallel/initialize_finalize.hpp
    include/bertini2/parallel/path_result.hpp
    include/bertini2/parallel/process_group.hpp
    include/bertini2/parallel/manager.hpp
    include/bertini2/parallel/worker.hpp
    include/bertini2/parallel/thread_pool.hpp
    include/bertini2/parallel/mpi_include.hpp
    include/bertini2/parallel/mpi_process_group.hpp
    include/bertini2/parallel/set_up_world.hpp
)

set(parallel_rootinclude_HEADERS
    include/bertini2/parallel.hpp
)

set(pool_headers
    include/bertini2/pool/pool.hpp
    include/bertini2/pool/system.hpp
)

set(system_headers
    include/bertini2/system/exact_number.hpp
    include/bertini2/system/gamma.hpp
    include/bertini2/system/parameter_homotopy.hpp
    include/bertini2/system/parameter_values.hpp
    include/bertini2/system/patch.hpp
    include/bertini2/system/precon.hpp
    include/bertini2/system/slice.hpp
    include/bertini2/system/slice_valued_parameter.hpp
    include/bertini2/system/start_base.hpp
    include/bertini2/system/start_systems.hpp
    include/bertini2/system/straight_line_program.hpp
    include/bertini2/system/system.hpp
)

set(system_start_headers
    include/bertini2/system/start/total_degree_linear_product.hpp
    include/bertini2/system/start/total_degree_binomial.hpp
    include/bertini2/system/start/mhom.hpp
    include/bertini2/system/start/user_start_system.hpp
    include/bertini2/system/start/utility.hpp
)

set(system_rootinclude_HEADERS
    include/bertini2/system.hpp
)

set(trackers_HEADERS
    include/bertini2/trackers/adaptive_precision_utilities.hpp
    include/bertini2/trackers/amp_criteria.hpp
    include/bertini2/trackers/amp_tracker.hpp
    include/bertini2/trackers/base_tracker.hpp
    include/bertini2/trackers/config.hpp
    include/bertini2/trackers/events.hpp
    include/bertini2/trackers/explicit_predictors.hpp
    include/bertini2/trackers/fixed_precision_tracker.hpp
    include/bertini2/trackers/fixed_precision_utilities.hpp
    include/bertini2/trackers/newton_corrector.hpp
    include/bertini2/trackers/newton_iteration.hpp
    include/bertini2/trackers/observers.hpp
    include/bertini2/trackers/ode_predictors.hpp
    include/bertini2/trackers/tracker.hpp
)

set(tracking_rootinclude_HEADERS
    include/bertini2/tracking.hpp
)

set(BERTINI2_LIBRARY_HEADERS
    ${endgames_headers}
    ${basics_headers}
    ${common_headers}
    ${detail_headers}
    ${function_tree_headers}
    ${io_headers}
    ${io_parsing_headers}
    ${io_parsing_settings_headers}
    ${nag_algorithms_headers}
    ${nag_algorithms_common_headers}
    ${nag_datatypes_headers}
    ${nag_datatypes_common_headers}
    ${parallel_headers}
    ${parallel_rootinclude_HEADERS}
    ${pool_headers}
    ${system_headers}
    ${system_start_headers}
    ${system_rootinclude_HEADERS}
    ${systeminclude_HEADERS}
    ${startinclude_HEADERS}
    ${trackers_HEADERS}
    ${tracking_header_files}
    ${tracking_rootinclude_HEADERS}
    ${trackersinclude_HEADERS}
)

set(basics_sources
    src/basics/random.cpp
    src/basics/flint_version.cpp
    src/basics/have_bertini.cpp
    src/basics/fast_allocator.cpp
    src/basics/stop_request.cpp
    src/basics/eigen_extensions.cpp
    src/basics/interval_dbl.cpp
    src/detail/sha256.cpp
    src/records/config_encoding.cpp
    src/records/derive.cpp
    src/records/records_directory.cpp
    src/records/load_system.cpp
    src/records/parameter_homotopy_definition.cpp
    src/records/what_each_path_runs_with.cpp
    src/records/answers.cpp
    src/records/producer.cpp
    src/records/stored_files.cpp
    src/version.cpp
)

set(function_tree_sources
    src/function_tree/node.cpp
    src/function_tree/gather.cpp
    src/function_tree/find.cpp
    src/function_tree/simplify.cpp
    src/function_tree/canonical.cpp
    src/function_tree/canonical_encoding.cpp
    src/function_tree/canonical_decoding.cpp
    src/function_tree/reintern.cpp
    src/function_tree/operators/arithmetic.cpp
    src/function_tree/operators/trig.cpp
    src/function_tree/operators/operator.cpp
    src/function_tree/symbols/special_number.cpp
    src/function_tree/symbols/differential.cpp
    src/function_tree/symbols/symbol.cpp
    src/function_tree/symbols/variable.cpp
    src/function_tree/symbols/number.cpp
    src/function_tree/roots/named_expression.cpp
)

set(parallel_sources
    src/parallel/parallel.cpp
    src/parallel/initialize_finalize.cpp
    src/parallel/process_group.cpp
)

set(system_source_files
    src/system/precon.cpp
    src/system/slice.cpp
    src/system/start_base.cpp
    src/system/system.cpp
    src/system/content_identity.cpp
    src/system/parameter_homotopy.cpp
    src/system/parameter_values.cpp
    src/system/canonical_decoding.cpp
    src/system/straight_line_program.cpp
    src/system/exact_number.cpp
    src/system/start/total_degree_linear_product.cpp
    src/system/start/total_degree_binomial.cpp
    src/system/start/mhom.cpp
    src/system/start/user_start_system.cpp
)

set(tracking_source_files
    src/tracking/explicit_predictors.cpp
)

# parsing a system from text: the Spirit grammar, instantiated once (#635)
set(io_source_files
    src/io/parsing/system_parsers.cpp
)

# explicit template instantiation TUs: the one home for the heavy
# endgame/zerodim instantiations (see ADR-0014); consumers get extern
# declarations from the umbrella headers and just link.
set(eti_source_files
    src/eti/endgames_eti.cpp
    src/eti/zero_dim_eti.cpp
    src/eti/zero_dim_blackbox_eti.cpp
)

set(BERTINI2_LIBRARY_SOURCES
    ${basics_sources}
    ${function_tree_sources}
    ${parallel_sources}
    ${system_source_files}
    ${tracking_source_files}
    ${io_source_files}
    ${eti_source_files}
)

set(BERTINI2_EXE_SOURCES
    src/blackbox/bertini.cpp
    src/blackbox/main_mode_switch.cpp
    src/blackbox/argc_argv.cpp
    src/blackbox/algorithm_builder.cpp
)

set(BERTINI2_EXE_HEADERS
    include/bertini2/blackbox/main_mode_switch.hpp
    include/bertini2/blackbox/argc_argv.hpp
    include/bertini2/blackbox/config.hpp
    include/bertini2/blackbox/algorithm_builder.hpp
    include/bertini2/blackbox/global_configs.hpp
    include/bertini2/blackbox/switches_zerodim.hpp
)


# this is correct if run from core, but not if from a higher level...
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)

# see https://stackoverflow.com/questions/25676277/cmake-target-include-directories-prints-an-error-when-i-try-to-add-the-source
# for more on these generator expressions, $<INSTALL_INTERFACE, etc.
add_library(bertini2 ${BERTINI2_LIBRARY_SOURCES}
                            ${BERTINI2_LIBRARY_HEADERS})
add_library(bertini2::bertini2 ALIAS bertini2)

# The (static) library is linked into the shared _pybertini Python module, so
# its objects must be position-independent. Previously this requirement was
# accidentally satisfied because every consumer recompiled the library sources
# itself (with -fPIC); now that the library is compiled once and linked, mark
# it PIC explicitly.
set_target_properties(bertini2 PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(bertini2
  SYSTEM PUBLIC
    ${GMP_INCLUDES}
    ${MPFR_INCLUDES}
    ${MPC_INCLUDES}
    ${FLINT_INCLUDES}
    # Treat Boost/Eigen headers as system so their (and their template
    # instantiations') warnings stay out of our build output. Boost is linked
    # below via raw ${Boost_LIBRARIES} (no include propagation), so its include
    # dir must be added here explicitly. Eigen3::Eigen is an imported target
    # (already SYSTEM by default), but we mark it explicitly to be robust.
    ${Boost_INCLUDE_DIRS}
    $<TARGET_PROPERTY:Eigen3::Eigen,INTERFACE_INCLUDE_DIRECTORIES>
)

target_include_directories(bertini2 PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/include>
    $<INSTALL_INTERFACE:include>  # <prefix>/include
    )

if(WIN32)
  target_compile_options(bertini2
                         PRIVATE $<$<CXX_COMPILER_ID:MSVC>:-bigobj -MP>)
  target_compile_definitions(bertini2 PUBLIC "HAVE_SNPRINTF")
endif()

# Boost.JSON is used header-only (records/records_directory.cpp includes <boost/json/src.hpp>), so
# no boost_json library is linked.  Without this, Boost's auto-linking on Windows asks the linker
# for boost_json.lib by name in every translation unit that includes <boost/json.hpp>, and the link
# fails wherever the linker does not happen to search a folder holding one.
target_compile_definitions(bertini2 PUBLIC BOOST_JSON_NO_LIB)

# producer info: the build's full version (5.0.0.dev13+geac889280; tools/b2_version.py, #623) and
# its git commit, regenerated at BUILD time (a configure-time capture would go stale between
# commits).  Content-compare in the script avoids churn.  Only src/version.cpp and
# src/records/producer.cpp include the header, so a new commit recompiles those two files and
# nothing else.  Do not put the version back on the command line as a compile definition: it
# changes with every commit, so every file would recompile and miss the compiler cache every time.
find_program(B2_VERSION_PYTHON NAMES python3 python)
# A wheel build knows its version already (scikit-build-core asked tools/b2_version.py); use exactly
# that one, so the C++ and the Python metadata cannot disagree.
set(B2_FIXED_VERSION "")
if(SKBUILD_PROJECT_VERSION_FULL)
    set(B2_FIXED_VERSION "${SKBUILD_PROJECT_VERSION_FULL}")
endif()
set(PRODUCER_INFO_HEADER "${CMAKE_CURRENT_BINARY_DIR}/generated/bertini2/records/producer_info.generated.hpp")
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated/bertini2/records")
add_custom_target(producer_info
    COMMAND ${CMAKE_COMMAND}
        -DSRC_DIR=${CMAKE_SOURCE_DIR}
        -DOUT_FILE=${PRODUCER_INFO_HEADER}
        "-DPYTHON=${B2_VERSION_PYTHON}"
        "-DFIXED_VERSION=${B2_FIXED_VERSION}"
        -P ${CMAKE_SOURCE_DIR}/cmake/GenerateProducerInfo.cmake
    BYPRODUCTS "${PRODUCER_INFO_HEADER}"
    COMMENT "capturing producer info (version, git commit)")
add_dependencies(bertini2 producer_info)
target_include_directories(bertini2 PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")

target_link_libraries(bertini2 PUBLIC ${GMP_LIBRARIES})
target_link_libraries(bertini2 PUBLIC ${MPFR_LIBRARIES})
target_link_libraries(bertini2 PUBLIC ${MPC_LIBRARIES})
target_link_libraries(bertini2 PUBLIC ${FLINT_LIBRARIES})
target_link_libraries(bertini2 PUBLIC Eigen3::Eigen)
target_link_libraries(bertini2 PUBLIC ${Boost_LIBRARIES})

# Faster multiprecision: route GMP/MPFR/MPC limb allocation through mimalloc (static, NON-override).
# We never replace the process malloc; bertini::InstallFastAllocator() installs an ownership-aware
# GMP memory hook that calls mi_*.  See bertini2/fast_allocator.hpp.  mimalloc is fetched + built
# from source (MIT license), so no system dependency is added and the wheel stays self-contained.
# Escape hatch: -DBERTINI2_FAST_ALLOC=OFF builds exactly as before (hook is a no-op).
if(BERTINI2_FAST_ALLOC)
    include(FetchContent)
    set(MI_OVERRIDE     OFF CACHE BOOL "" FORCE)  # do NOT hijack the process malloc; we call mi_* explicitly
    set(MI_BUILD_SHARED OFF CACHE BOOL "" FORCE)
    set(MI_BUILD_STATIC ON  CACHE BOOL "" FORCE)
    set(MI_BUILD_OBJECT OFF CACHE BOOL "" FORCE)
    set(MI_BUILD_TESTS  OFF CACHE BOOL "" FORCE)
    # CRITICAL for the dlopen-ed Python extension on glibc Linux: mimalloc otherwise builds with
    # -ftls-model=initial-exec, whose TLS must come from the limited static-TLS surplus.  When
    # _pybertini.so (with mimalloc statically linked) is dlopen-ed, that surplus is exhausted and
    # import fails with "cannot allocate memory in static TLS block".  Local-dynamic TLS is the
    # dlopen-compatible model.  (Windows/macOS are unaffected, but the option is harmless there.)
    set(MI_LOCAL_DYNAMIC_TLS ON CACHE BOOL "" FORCE)
    FetchContent_Declare(mimalloc
        GIT_REPOSITORY https://github.com/microsoft/mimalloc.git
        GIT_TAG        v2.1.7)
    FetchContent_MakeAvailable(mimalloc)
    set_target_properties(mimalloc-static PROPERTIES POSITION_INDEPENDENT_CODE ON)
    # mimalloc builds itself with -Wall -Wextra -Wpedantic, and clang-cl reads -Wall as -Weverything,
    # so on Windows every one of its files printed pages of -Wpadded / -Wundef about its own
    # headers.  Its warnings are not ours to fix: compile it silently, everywhere.  Only its own
    # sources; bertini2 includes mimalloc.h alone, and keeps its warnings.
    target_compile_options(mimalloc-static PRIVATE -w)
    target_link_libraries(bertini2 PUBLIC mimalloc-static)
    target_compile_definitions(bertini2 PUBLIC BERTINI2_HAVE_MIMALLOC)
    message(STATUS "bertini2: multiprecision allocator = mimalloc (static, non-override)")
else()
    message(STATUS "bertini2: multiprecision allocator = system (BERTINI2_FAST_ALLOC=OFF)")
endif()

# MPI is a library of its own, bertini2_mpi, and nothing else (#620).  bertini2 itself, the Python
# bindings and the ordinary tests include no MPI and carry no MPI definition, so they compile to
# the same code with or without MPI, and turning MPI on builds only bertini2_mpi and relinks the
# CLI.  Do not add BERTINI2_HAVE_MPI or MPI::MPI_CXX to bertini2 again: every file would then
# depend on whether MPI is on, and MPI and non-MPI builds would share no object and no cache entry.
if(ENABLE_MPI)
    # set_up_world_mpi.cpp is here, not in the programs that call it, so that no source outside this
    # library includes <mpi.h>: MPI's include path and definitions are PRIVATE, and a program that
    # links bertini2_mpi gets only its link line.
    add_library(bertini2_mpi STATIC src/parallel/mpi_process_group.cpp src/parallel/set_up_world_mpi.cpp)
    add_library(bertini2::bertini2_mpi ALIAS bertini2_mpi)
    set_target_properties(bertini2_mpi PROPERTIES POSITION_INDEPENDENT_CODE ON)
    # We use only the MPI C API.  Including <mpi.h> from C++ otherwise pulls in the deprecated
    # MPI C++ bindings (the MPI:: namespace / mpicxx.h), which MPICH compiles in by default and
    # which fail to build under modern C++ (clang especially) -- so the project compiled with
    # OpenMPI but not MPICH.  These macros tell both implementations to skip the C++ bindings.
    target_compile_definitions(bertini2_mpi PRIVATE MPICH_SKIP_MPICXX OMPI_SKIP_MPICXX)
    target_link_libraries(bertini2_mpi PUBLIC bertini2 PRIVATE MPI::MPI_CXX)
    message(STATUS "bertini2_mpi: plain C MPI support (no Boost.MPI)")
endif()


if(SUFFIX_SO_VERSION)
  set_target_properties(bertini2 PROPERTIES SOVERSION ${PROJECT_VERSION})
endif(SUFFIX_SO_VERSION)

add_executable(bertini2_exe)
target_sources(bertini2_exe PUBLIC ${BERTINI2_EXE_SOURCES} ${BERTINI2_EXE_HEADERS})
target_link_libraries(bertini2_exe ${Boost_LIBRARIES} bertini2)
# One of two sources says whether the CLI's world is MPI (#620); no compile definition does.
# The Python module chooses the same way (python_bindings/CMakeLists.txt).
if(ENABLE_MPI)
    target_link_libraries(bertini2_exe bertini2_mpi)
else()
    target_sources(bertini2_exe PRIVATE src/parallel/set_up_world_serial.cpp)
endif()
set_target_properties(bertini2_exe PROPERTIES OUTPUT_NAME bertini2)
# On MSVC/lld-link, linking an executable with OUTPUT_NAME matching the static library
# (bertini2) causes lld-link to write bertini2.lib as an import library, overwriting
# the static archive. /NOIMPLIB suppresses the import library entirely.
if(MSVC)
  target_link_options(bertini2_exe PRIVATE /NOIMPLIB)
endif()

# Precompile the four blackbox headers that collectively cover all exe source files.
# algorithm_builder.hpp is the heaviest (pulls in full tracking + NAG algorithm
# machinery); the others are lighter but still include significant Bertini subsystems.
target_precompile_headers(bertini2_exe PRIVATE
    <bertini2/eigen_extensions.hpp>
    <bertini2/blackbox/argc_argv.hpp>
    <bertini2/blackbox/main_mode_switch.hpp>
    <bertini2/blackbox/algorithm_builder.hpp>
    <bertini2/parallel.hpp>
)

# clang validates a PCH by the mtime of its input; when the wheel build configures
# twice in one job (test build + wheel build sharing bld/), cmake regenerates an
# IDENTICAL cmake_pch.cxx with a fresh mtime and clang refuses the still-valid PCH
# ("has been modified since the precompiled header was built: mtime changed").
# -fno-pch-timestamp exists precisely for this (see the ccache docs on PCH).
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    target_compile_options(bertini2_exe PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:SHELL:-Xclang -fno-pch-timestamp>")
endif()

# todo: this should be made a devmode thing
#target_compile_options(bertini2 PRIVATE -Wall -Wextra)

# auditwheel rejects the wheel ("depends on unsupported ISA extensions") because the
# *executable* -- unlike a .so -- links the manylinux/AlmaLinux 9 CRT startup objects
# (Scrt1.o etc.), which carry a GNU_PROPERTY note declaring an x86-64-v2 ISA requirement.
# Our own code is compiled to the v1 baseline (the _pybertini .so, built from the same
# sources, passes auditwheel), so that note is a spurious artifact of the distro CRT.
# Strip it from the exe so auditwheel sees the true (v1) requirement.  Wheel/Linux only.
if(SKBUILD AND UNIX AND NOT APPLE AND CMAKE_OBJCOPY)
  add_custom_command(TARGET bertini2_exe POST_BUILD
    COMMAND ${CMAKE_OBJCOPY} --remove-section .note.gnu.property $<TARGET_FILE:bertini2_exe>
    COMMENT "Stripping .note.gnu.property from bertini2 CLI (drops the distro CRT's x86-64-v2 ISA marking)")
endif()

# From-source DEV / editable builds (NOT the wheel): mirror the freshly-built CLI into the
# source-tree package at python/bertini/_bin/bertini2, so the console-script shim
# (python/bertini/_cli.py, which an editable `pip install -e .` redirects to the source tree,
# and which looks for _bin/ beside itself) finds the binary.  An editable install is a
# scikit-build build too (SKBUILD set, SKBUILD_STATE "editable"), so it needs this rule as much
# as a plain build does.  A wheel build instead uses the install(TARGETS ... DESTINATION _bin)
# rule below.  Together these keep EVERY build path delivering the `bertini2` command: wheel
# (`pip install .`), editable (`pip install -e .`), and plain in-tree builds.  Guarded on the
# package dir existing so a stand-alone `core/` build does not create a stray tree.
if((NOT SKBUILD OR SKBUILD_STATE STREQUAL "editable") AND EXISTS ${CMAKE_SOURCE_DIR}/python/bertini)
  add_custom_command(TARGET bertini2_exe POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_SOURCE_DIR}/python/bertini/_bin
    COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:bertini2_exe> ${CMAKE_SOURCE_DIR}/python/bertini/_bin/bertini2
    COMMENT "Syncing bertini2 CLI into python/bertini/_bin (editable / from-source dev installs)")
endif()

# Ship the blackbox CLI inside the Python wheel so `pip install bertini2` puts a
# `bertini2` command on PATH (see the [project.scripts] shim in pyproject.toml and
# python/bertini/_cli.py).  Under scikit-build (SKBUILD) the whole install tree is
# rooted at the `bertini` package (wheel.install-dir = "bertini"), so RUNTIME
# DESTINATION _bin lands the exe at bertini/_bin/bertini2 -- next to _pybertini and
# the libs that auditwheel/delocate vendor.  We set INSTALL_RPATH so the exe finds
# those vendored shared libs even if the repair tool does not patch executables:
#   - auditwheel  -> vendored libs in top-level bertini2.libs/  ($ORIGIN/../../bertini2.libs)
#   - delocate    -> vendored libs in bertini/.dylibs           (@loader_path/../.dylibs)
#   - $ORIGIN/.. and ../lib cover libbertini2 installed into the package tree itself.
# A normal (non-wheel) `cmake --install` keeps the usual bin/ location.
#
# The exe install is tagged COMPONENT cli so a user who wants ONLY the solver -- no Python, no
# library/headers -- can `cmake --install build --component cli` and get just bin/bertini2.  The exe
# statically links libbertini2.a, so the CLI-only install is self-contained re: our code (it still
# needs Boost/GMP/MPFR/MPC/MPI shared libs, as any from-source build does).  A plain `cmake --install`
# (no --component) still installs everything.
if(SKBUILD)
  install(TARGETS bertini2_exe RUNTIME DESTINATION _bin COMPONENT cli)
  if(APPLE)
    set_target_properties(bertini2_exe PROPERTIES
      INSTALL_RPATH "@loader_path/../../bertini2.libs;@loader_path/../.dylibs;@loader_path/..;@loader_path/../lib")
  elseif(UNIX)
    set_target_properties(bertini2_exe PROPERTIES
      INSTALL_RPATH "$ORIGIN/../../bertini2.libs;$ORIGIN/..;$ORIGIN/../lib")
  endif()
else()
  install(TARGETS bertini2_exe RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT cli)
endif()

install(
  TARGETS bertini2
  EXPORT ${TARGETS_EXPORT_NAME}
  PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  INCLUDES
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_header_group(${PROJECT_NAME}_HEADERS)
add_source_group(${PROJECT_NAME}_SOURCES)

install(
    TARGETS bertini2
    ARCHIVE DESTINATION "lib"
    LIBRARY DESTINATION "lib"
    COMPONENT library
)

# The MPI library beside the core, so a standalone build of the bindings, or a C++ program that
# uses MpiProcessGroup, can link it (python_bindings/CMakeLists.txt looks for it).
if(ENABLE_MPI)
    install(
        TARGETS bertini2_mpi
        ARCHIVE DESTINATION "lib"
        LIBRARY DESTINATION "lib"
        COMPONENT library
    )
endif()

install(
    FILES ${BERTINI2_EXE_HEADERS}
    DESTINATION "include/bertini2/blackbox"
)

install(
    FILES ${function_tree_headers_rootinclude_HEADERS} ${parallel_rootinclude_HEADERS} ${system_rootinclude_HEADERS} ${tracking_rootinclude_HEADERS} ${parallel_rootinclude_HEADERS} ${system_rootinclude_HEADERS} ${tracking_rootinclude_HEADERS}
    DESTINATION "include/bertini2"
)

install(
    FILES ${CMAKE_BINARY_DIR}/include/bertini2/config.hpp
    DESTINATION "include/bertini2"
)

install(
    FILES ${endgames_headers}
    DESTINATION "include/bertini2/endgames"
)

install(
    FILES ${trackers_headers}
    DESTINATION "include/bertini2/trackers"
)

install(
    FILES ${basics_rootinclude_headers}
    DESTINATION "include/bertini2"
)

install(
    FILES ${common_headers}
    DESTINATION "include/bertini2/common"
)

install(
    FILES ${detail_headers}
    DESTINATION "include/bertini2/detail"
)

install(
    FILES ${function_tree_headers}
    DESTINATION "include/bertini2/function_tree"
)

install(
    FILES ${function_tree_headers_rootinclude_HEADERS}#
    DESTINATION "include/bertini2"
)

install(
    FILES ${functiontree_operators_HEADERS}
    DESTINATION "include/bertini2/function_tree/operators"
)

install(
    FILES ${functiontree_symbols_HEADERS}
    DESTINATION "include/bertini2/function_tree/symbols"
)

install(
    FILES ${functiontree_roots_HEADERS}
    DESTINATION "include/bertini2/function_tree/roots/"
)

install(
    FILES ${io_headers}
    DESTINATION "include/bertini2/io"
)

install(
    FILES ${io_parsing_headers}
    DESTINATION "include/bertini2/io/parsing"
)

install(
    FILES ${io_parsing_settings_headers}
    DESTINATION "include/bertini2/io/parsing/settings_parsers"
)

install(
    FILES ${nag_algorithms_headers}
    DESTINATION "include/bertini2/nag_algorithms"
)

install(
    FILES ${nag_algorithms_common_headers}
    DESTINATION "include/bertini2/nag_algorithms/common"
)

install(
    FILES ${nag_datatypes_headers}
    DESTINATION "include/bertini2/nag_datatypes"
)

install(
    FILES ${nag_datatypes_common_headers}
    DESTINATION "include/bertini2/nag_datatypes/common"
)

install(
    FILES ${parallel_headers}
    DESTINATION "include/bertini2/parallel"
)

install(
    FILES ${parallel_rootinclude_HEADERS}
    DESTINATION "include/bertini2"
)

install(
    FILES ${pool_headers}
    DESTINATION "include/bertini2/pool"
)

install(
    FILES ${system_headers}
    DESTINATION "include/bertini2/system"
)

install(
    FILES ${system_start_headers}
    DESTINATION "include/bertini2/system/start"
)

install(
    FILES ${system_rootinclude_HEADERS}
    DESTINATION "include/bertini2"
)

install(
    FILES ${tracking_rootinclude_HEADERS}
    DESTINATION "include/bertini2"
)

install(
    FILES ${trackers_HEADERS}
    DESTINATION "include/bertini2/trackers"
)

install(
    FILES ${settings_headers}
    DESTINATION "include/bertini2/settings"
)

install(
    FILES ${tracking_header_files}
    DESTINATION "include/bertini2/tracking"
)

###################
#
#
#       UNIT TESTING
#
#
#############





if (ENABLE_UNIT_TESTING)

    enable_testing()

    # ---- what every test file compiles and links with (#635) ----

    add_library(b2_test_support INTERFACE)
    target_include_directories(b2_test_support INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")
    target_link_libraries(b2_test_support INTERFACE ${Boost_LIBRARIES} bertini2)

    # The test files compile at -O1, the library at -O3.  Measured (#635): the test files' compile
    # CPU drops by 13% and no test runs slower, because the code a test spends its time in is the
    # library's.  At -O0 they compile in 40% less CPU but the solve-level tests run three times as
    # long.  clang-cl spells it /clang:-O1 (its own /O1 means "small code").  Empty: the build
    # type's flags alone.
    #
    # Not with AppleClang before 21: built by AppleClang 17 (macos-15 runners, 2026-12) with its
    # tests at -O1 and the library at -O3, test_classic let Spirit's expectation_failure escape the
    # grammar's own on_error handler, so a parse error arrived without its message; with the tests
    # at -O3 it passes, as it does at -O1 with AppleClang 21 (#635).  Do not drop this test while
    # CI's macOS compiler is older than 21: what escapes there is a wrong answer, not a slow one.
    if(MSVC AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
        set(_b2_test_opt_default "/clang:-O1")
    elseif(MSVC)
        set(_b2_test_opt_default "")
    elseif(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 21)
        set(_b2_test_opt_default "")
    else()
        set(_b2_test_opt_default "-O1")
    endif()
    set(BERTINI2_TEST_OPTIMIZATION "${_b2_test_opt_default}" CACHE STRING
        "Optimization flag for the C++ test files, after the build type's (the library keeps its own)")
    if(BERTINI2_TEST_OPTIMIZATION AND CMAKE_BUILD_TYPE STREQUAL "Release")
        target_compile_options(b2_test_support INTERFACE ${BERTINI2_TEST_OPTIMIZATION})
    endif()

    # Unity batches: the test files of one executable compile eight to a translation unit, so the
    # headers and templates they share are parsed, instantiated and optimized once per batch rather
    # than once per file.  Measured (#635), every test executable from clean at -j4: 449 CPU-seconds
    # instead of 708, 116 s instead of 178; batches of 4 gave 491, and the heaviest batch peaks at
    # 2.3 GB at either size.  On in CI, off by default: a changed test file recompiles its whole
    # batch, which slows the loop of writing one test.  Each test file's body is in a namespace of
    # its own (<file>_tests), so files can share a translation unit.
    option(BERTINI2_TEST_UNITY_BUILD "Compile the C++ test files in unity batches (CI does)" OFF)
    set(BERTINI2_TEST_UNITY_BATCH_SIZE 8 CACHE STRING "Test files per unity batch")

    # The Boost.Test main and the fixtures every test executable shares: one object, compiled once.
    add_library(b2_test_main OBJECT test/utility/test_main.cpp)
    target_link_libraries(b2_test_main PRIVATE b2_test_support)

    # The globals and precision fixture of the tests of the core classes (test/utility/class_globals.hpp).
    add_library(b2_test_class_globals OBJECT test/utility/class_globals.cpp)
    target_link_libraries(b2_test_class_globals PRIVATE b2_test_support)

    # Labels a suite can carry, as Boost.Test labels in its source; see B2DiscoverTestSuites.cmake.
    set(B2_TEST_LABELS ambient_threads slow)
    set(B2_DISCOVER_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/../cmake/B2DiscoverTestSuites.cmake")

    # b2_add_test_executable(<name> SOURCES <files...> [LINK <objects or libraries...>] [NO_DISCOVERY])
    #
    # A test executable: its sources, the shared main, and one ctest test per top-level suite,
    # named <name>/<suite>, found when ctest starts.  NO_DISCOVERY leaves registering it to the caller.
    function(b2_add_test_executable name)
        cmake_parse_arguments(PARSE_ARGV 1 arg "NO_DISCOVERY" "" "SOURCES;LINK")
        add_executable(${name} ${arg_SOURCES})
        target_link_libraries(${name} PRIVATE b2_test_main b2_test_support ${arg_LINK})
        if(BERTINI2_TEST_UNITY_BUILD)
            set_target_properties(${name} PROPERTIES UNITY_BUILD ON
                                  UNITY_BUILD_BATCH_SIZE ${BERTINI2_TEST_UNITY_BATCH_SIZE})
        endif()
        if(arg_NO_DISCOVERY)
            return()
        endif()
        set(suites_file "${CMAKE_CURRENT_BINARY_DIR}/${name}_suites.cmake")
        file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/${name}_include-$<CONFIG>.cmake" CONTENT
"if(EXISTS [=[$<TARGET_FILE:${name}>]=])
    if(NOT EXISTS [=[${suites_file}]=] OR [=[$<TARGET_FILE:${name}>]=] IS_NEWER_THAN [=[${suites_file}]=])
        execute_process(COMMAND [=[${CMAKE_COMMAND}]=]
            [=[-DTEST_EXECUTABLE=$<TARGET_FILE:${name}>]=] [=[-DTARGET=${name}]=]
            [=[-DSUITES_FILE=${suites_file}]=] [=[-DKNOWN_LABELS=${B2_TEST_LABELS}]=]
            -P [=[${B2_DISCOVER_SCRIPT}]=]
            RESULT_VARIABLE b2_discovery_result)
        if(NOT b2_discovery_result EQUAL 0)
            message(WARNING [=[Could not list the suites of ${name}; it runs as one test.]=])
            file(WRITE [=[${suites_file}]=] [=[add_test(${name} \"$<TARGET_FILE:${name}>\")
set_tests_properties(${name} PROPERTIES LABELS ${name})
]=])
        endif()
    endif()
    include([=[${suites_file}]=])
else()
    add_test([=[${name}_NOT_BUILT]=] [=[${name}_NOT_BUILT]=])
endif()
")
        # a single-config generator names the file with an empty config; include whichever exists
        set_property(DIRECTORY APPEND PROPERTY TEST_INCLUDE_FILES
            "${CMAKE_CURRENT_BINARY_DIR}/${name}_include-${CMAKE_BUILD_TYPE}.cmake")
    endfunction()

    # ---- the executables, one per subsystem ----

    # The core classes, which were one executable, test_classes; each links their shared globals.
    b2_add_test_executable(test_numbers LINK b2_test_class_globals SOURCES
        test/numbers/boost_multiprecision_test.cpp
        test/numbers/fundamentals_test.cpp
        test/numbers/precision_propagation_test.cpp
        test/numbers/precision_api_test.cpp
        test/numbers/complex_test.cpp
        test/numbers/eigen_test.cpp
        test/numbers/lu_bench_test.cpp
        test/numbers/singular_values_test.cpp
        test/numbers/frobenius_norm_test.cpp
        test/numbers/random_draws_test.cpp
    )

    b2_add_test_executable(test_intervals LINK b2_test_class_globals SOURCES
        test/intervals/interval_dbl_test.cpp
        test/intervals/interval_mp_test.cpp
        test/intervals/interval_dbl_evaluation_test.cpp
        test/intervals/interval_evaluation_test.cpp
        test/intervals/evaluation_precision_test.cpp
    )

    b2_add_test_executable(test_symbolics LINK b2_test_class_globals SOURCES
        test/symbolics/function_tree_transform.cpp
        test/symbolics/structural_hash_test.cpp
        test/symbolics/canonical_encoding_test.cpp
        test/symbolics/canonical_decoding_test.cpp
        test/symbolics/print_dialect_test.cpp
        test/symbolics/reintern_test.cpp
        test/symbolics/interning_test.cpp
        test/symbolics/node_serialization_test.cpp
        test/symbolics/eval_expression_test.cpp
        test/symbolics/named_expression_test.cpp
    )

    b2_add_test_executable(test_system LINK b2_test_class_globals SOURCES
        test/system/system_test.cpp
        test/system/system_identity_test.cpp
        test/system/slp_test.cpp
        test/system/slp_intern_test.cpp
        test/system/homogenization_test.cpp
        test/system/patch_test.cpp
        test/system/slice_test.cpp
        test/system/slice_parameters_test.cpp
        test/system/parameter_homotopy_test.cpp
        test/system/auxiliary_coordinates_test.cpp
        test/system/system_printing_test.cpp
        test/system/parameters_test.cpp
        test/system/parameter_values_text_test.cpp
    )

    b2_add_test_executable(test_start_systems LINK b2_test_class_globals SOURCES
        test/start_systems/start_system_test.cpp
        test/start_systems/start_system_interop_test.cpp
        test/start_systems/m_hom_start_system.cpp
        test/start_systems/products_of_linears_block_test.cpp
        test/start_systems/linear_forms_block_test.cpp
        test/start_systems/blend_block_test.cpp
        test/start_systems/randomization_block_test.cpp
        test/start_systems/moving_homotopy_test.cpp
        test/start_systems/path_substitution_test.cpp
        test/start_systems/system_blocks_test.cpp
        test/start_systems/degrees_test.cpp
    )

    b2_add_test_executable(test_records LINK b2_test_class_globals SOURCES
        test/records/sha256_test.cpp
        test/records/config_digest_test.cpp
        test/records/encoding_registry_test.cpp
        test/records/seeded_randomness_test.cpp
        test/records/records_directory_test.cpp
    )

    b2_add_test_executable(test_blackbox SOURCES
        test/blackbox/zerodim.cpp
        test/blackbox/parsing.cpp
    )

    b2_add_test_executable(test_classic SOURCES
        test/classic/classic_parsing_test.cpp
    )

    b2_add_test_executable(test_endgames SOURCES
        test/endgames/operating_zone_test.cpp
        test/endgames/generic_interpolation.hpp
        test/endgames/interpolation.cpp
        test/endgames/generic_pseg_test.hpp
        test/endgames/amp_powerseries_test.cpp
        test/endgames/fixed_double_powerseries_test.cpp
        test/endgames/fixed_multiple_powerseries_test.cpp
        test/endgames/generic_cauchy_test.hpp
        test/endgames/amp_cauchy_test.cpp
        test/endgames/fixed_double_cauchy_test.cpp
        test/endgames/fixed_multiple_cauchy_test.cpp
    )

    b2_add_test_executable(test_generating SOURCES
        test/generating/mpfr_float.cpp
        test/generating/mpfr_complex.cpp
        test/generating/double.cpp
        test/generating/std_complex.cpp
    )

    b2_add_test_executable(test_nag_algorithms SOURCES
        test/nag_algorithms/zero_dim.cpp
        test/nag_algorithms/threaded_solve.cpp
        test/nag_algorithms/path_observers.cpp
        test/nag_algorithms/zero_dim_records.cpp
        test/nag_algorithms/numerical_irreducible_decomposition.cpp
        test/nag_algorithms/trace.cpp
        test/nag_algorithms/newton_refine.cpp
        test/nag_algorithms/krawczyk.cpp
        test/nag_algorithms/krawczyk_in_double.cpp
        test/nag_algorithms/solver_header_and_parsed_configs.cpp
        test/nag_algorithms/endgame_none.cpp
        test/nag_algorithms/postprocess_endgame.cpp
        test/nag_algorithms/result_views.cpp
        test/nag_algorithms/settings_per_path.cpp
        test/nag_algorithms/values_per_path.cpp
        test/nag_algorithms/random_streams.cpp
        test/nag_algorithms/pair_loops_by_label.cpp
        test/nag_algorithms/parameter_homotopy_definition.cpp
        test/nag_algorithms/parameter_homotopy_records.cpp
    )

    # Solves on process groups, the whole world and each half of a split one (#620).  Only with
    # MPI, on four processes; each runs its paths on two threads, so the threaded worker is used.
    # Not on Windows: there bertini2_mpi is built against MS-MPI, but no MPI program has been run
    # in CI, as the CLI's MPI identity test is not (tools/ci_cpp_tests.sh runs on Linux and macOS).
    if(ENABLE_MPI AND NOT WIN32)
        # the one test that uses MPI itself (it splits the world), so it takes MPI directly
        b2_add_test_executable(test_process_groups NO_DISCOVERY
            SOURCES test/parallel/process_groups.cpp
            LINK bertini2_mpi MPI::MPI_CXX)
        target_compile_definitions(test_process_groups PRIVATE MPICH_SKIP_MPICXX OMPI_SKIP_MPICXX)
        add_test(NAME test_process_groups
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:test_process_groups> ${MPIEXEC_POSTFLAGS})
        # Open MPI refuses more processes than it counts cores (a macOS runner has three, an x86_64
        # Linux runner two physical cores behind four vCPUs) unless told to oversubscribe, and binds
        # each to a core its two threads would then share.  Said through Open MPI's environment
        # variables -- 5's (PRTE_MCA_*) and 4's (OMPI_MCA_*) -- which MPICH ignores, rather than by
        # detecting the MPI and adding flags: detection from `mpiexec --version` missed Ubuntu's
        # Open MPI 5, and the test failed to launch there.  Four processes of two threads each:
        # ctest counts it as eight of its slots.
        set_tests_properties(test_process_groups PROPERTIES TIMEOUT 600 PROCESSORS 8
            LABELS "test_process_groups;slow" ENVIRONMENT
            "BERTINI_NUM_THREADS=2;PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe;PRTE_MCA_hwloc_default_binding_policy=none;OMPI_MCA_rmaps_base_oversubscribe=1;OMPI_MCA_hwloc_base_binding_policy=none")
    endif()

    b2_add_test_executable(test_nag_datatypes SOURCES
        test/nag_datatypes/witness_set.cpp
        test/nag_datatypes/numerical_irreducible_decomposition.cpp
    )

    b2_add_test_executable(test_pool SOURCES
        test/pools/pool_test.cpp
    )

    b2_add_test_executable(test_settings SOURCES
        test/settings/settings_test.cpp
        test/settings/classic_settings_test.cpp
    )

    b2_add_test_executable(test_tracking_basics SOURCES
        test/tracking_basics/newton_correct_test.cpp
        test/tracking_basics/euler_test.cpp
        test/tracking_basics/heun_test.cpp
        test/tracking_basics/higher_predictor_test.cpp
        test/tracking_basics/tracking_basics_test.cpp
        test/tracking_basics/fixed_precision_tracker_test.cpp
        test/tracking_basics/amp_criteria_test.cpp
        test/tracking_basics/amp_tracker_test.cpp
        test/tracking_basics/path_observers.cpp
        test/tracking_basics/expand_to_function_tree_test.cpp
        test/tracking_basics/amp_jacobian_estimate_test.cpp
        test/tracking_basics/adaptive_precision_bounds_test.cpp
    )

    # What b2 relies on from FLINT, checked on every platform: rigorous enclosures, exact
    # mpfr <-> arf conversion, one GMP shared with b2, a zero-filled acb being an exact zero.
    b2_add_test_executable(test_flint SOURCES
        test/flint/flint_test.cpp
    )
    if(NOT MSVC)
        # Boost.Interval's directed rounding is rigorous only if the optimizer respects the
        # FPU rounding mode; this flag tells GCC and Clang not to assume round-to-nearest.
        set_source_files_properties(test/flint/flint_test.cpp PROPERTIES COMPILE_OPTIONS "-frounding-math")
    endif()

endif (ENABLE_UNIT_TESTING)

# NOTE (issue #287): the Windows /WHOLEARCHIVE + /FORCE:MULTIPLE workaround that used to
# live here is gone.  It existed only because the ExplicitRKPredictor Butcher tables were
# data-only statics in explicit_predictors.obj that lld-link wouldn't pull; they are now
# C++17 inline members in the header (COMDAT-emitted in each using TU), so the normal
# archive pull + COMDAT folding suffices -- no whole-archive, hence no /FORCE:MULTIPLE.
