cmake_minimum_required(VERSION 3.21)
project(pancake LANGUAGES CXX)

# Configuration
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(WIN32)
    set(PANCAKE_GUI_DEFAULT ON)
else()
    set(PANCAKE_GUI_DEFAULT OFF)
endif()

option(PANCAKE_BUILD_SOLVER "Build the MPI/PETSc solver and CLI executable" ON)
option(PANCAKE_BUILD_TESTS "Build solver tests" ON)
option(PANCAKE_BUILD_BUBBLE "Build the experimental bubble solver" OFF)
# MinGW: link pancake.exe and the tests statically (PETSc, BLAS, METIS, GCC and
# Fortran runtimes), so the solver needs no DLL besides msmpi.dll from the
# Microsoft MPI install. Needs the static libraries of MSYS2 PETSc and
# mingw-w64-x86_64-gcc-fortran (libgfortran.a).
option(PANCAKE_STATIC_SOLVER "Link the solver statically (MinGW): no runtime DLLs except msmpi.dll" OFF)
if(PANCAKE_BUILD_BUBBLE AND NOT PANCAKE_BUILD_SOLVER)
    message(FATAL_ERROR "PANCAKE_BUILD_BUBBLE requires PANCAKE_BUILD_SOLVER for MPI/PETSc discovery")
endif()
option(PANCAKE_BUILD_GUI "Build the native Windows config GUI" ${PANCAKE_GUI_DEFAULT})

configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/config.txt
    ${CMAKE_CURRENT_BINARY_DIR}/config.txt
    COPYONLY)

# Release identity: `pancake --version`, the first log line and
# gui_key_results.json carry it. The source id is a SHA-256 prefix over src/
# (so the delivered source package, which has no .git, still identifies its
# build), followed by the git commit when built from a checkout. Both are taken
# at configure time: configure a fresh build directory for a release.
set(PANCAKE_VERSION "1.0.0")
if(NOT PANCAKE_SOURCE_ID)
    file(GLOB_RECURSE PANCAKE_ID_FILES LIST_DIRECTORIES false
        ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/src/*.hpp
        ${CMAKE_CURRENT_SOURCE_DIR}/src/*.h
        ${CMAKE_CURRENT_SOURCE_DIR}/src/*.in)
    list(SORT PANCAKE_ID_FILES)
    set(PANCAKE_ID_TEXT "")
    foreach(id_file IN LISTS PANCAKE_ID_FILES)
        file(SHA256 ${id_file} id_hash)
        file(RELATIVE_PATH id_name ${CMAKE_CURRENT_SOURCE_DIR} ${id_file})
        string(APPEND PANCAKE_ID_TEXT "${id_name} ${id_hash}\n")
    endforeach()
    string(SHA256 PANCAKE_ID_SHA "${PANCAKE_ID_TEXT}")
    string(SUBSTRING ${PANCAKE_ID_SHA} 0 12 PANCAKE_SOURCE_ID)
    find_package(Git QUIET)
    if(GIT_FOUND AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/.git)
        execute_process(COMMAND ${GIT_EXECUTABLE} describe --always --dirty --abbrev=10
            WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
            OUTPUT_VARIABLE PANCAKE_GIT_DESCRIBE OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET RESULT_VARIABLE PANCAKE_GIT_RESULT)
        if(PANCAKE_GIT_RESULT EQUAL 0 AND PANCAKE_GIT_DESCRIBE)
            string(APPEND PANCAKE_SOURCE_ID ", git ${PANCAKE_GIT_DESCRIBE}")
        endif()
    endif()
endif()
string(TIMESTAMP PANCAKE_BUILD_DATE "%Y-%m-%d" UTC)
set(PANCAKE_VERSION_DIR ${CMAKE_CURRENT_BINARY_DIR}/generated_version)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/src/version.hpp.in
    ${PANCAKE_VERSION_DIR}/pancake_version.hpp @ONLY)
message(STATUS "pancake ${PANCAKE_VERSION} (source ${PANCAKE_SOURCE_ID}, built ${PANCAKE_BUILD_DATE})")

set(PANCAKE_CASE_CONFIGS
    config_r410a_fw68d.txt
    config_r290_pz68.txt
    config_r290_pz68_quick.txt
    config_r290_pz68_table.txt)

foreach(PANCAKE_CASE_CONFIG IN LISTS PANCAKE_CASE_CONFIGS)
    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/${PANCAKE_CASE_CONFIG}
        ${CMAKE_CURRENT_BINARY_DIR}/${PANCAKE_CASE_CONFIG}
        COPYONLY)
endforeach()

function(pancake_copy_default_config target_name)
    add_custom_command(TARGET ${target_name} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/config.txt"
            "$<TARGET_FILE_DIR:${target_name}>/config.txt"
        COMMENT "Copying config.txt next to target executable"
        VERBATIM)
endfunction()

function(pancake_copy_case_configs target_name)
    foreach(PANCAKE_CASE_CONFIG IN LISTS PANCAKE_CASE_CONFIGS)
        add_custom_command(TARGET ${target_name} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                "${CMAKE_CURRENT_SOURCE_DIR}/${PANCAKE_CASE_CONFIG}"
                "$<TARGET_FILE_DIR:${target_name}>/${PANCAKE_CASE_CONFIG}"
            COMMENT "Copying ${PANCAKE_CASE_CONFIG} next to target executable"
            VERBATIM)
    endforeach()
endfunction()

# Property-table CSVs (data/) are referenced by relative path in the case configs
# (e.g. data/R290_PZ68S/r290_pz68s.csv). The solver resolves those against the
# config's directory, so the data tree must sit next to the copied configs - copy
# it beside the executable too, or a TABLE run from the build dir fails validation.
function(pancake_copy_data_dir target_name)
    add_custom_command(TARGET ${target_name} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
            "${CMAKE_CURRENT_SOURCE_DIR}/data"
            "$<TARGET_FILE_DIR:${target_name}>/data"
        COMMENT "Copying data/ (property-table CSVs) next to ${target_name}"
        VERBATIM)
endfunction()

function(pancake_deploy_mingw_runtime target_name)
    if(MINGW AND NOT PANCAKE_STATIC_SOLVER)
        get_filename_component(PANCAKE_MINGW_BIN "${CMAKE_CXX_COMPILER}" DIRECTORY)
        add_custom_command(TARGET ${target_name} POST_BUILD
            COMMAND ${CMAKE_COMMAND}
                "-DPANCAKE_TARGET_FILE=$<TARGET_FILE:${target_name}>"
                "-DPANCAKE_TARGET_DIR=$<TARGET_FILE_DIR:${target_name}>"
                "-DPANCAKE_MINGW_BIN=${PANCAKE_MINGW_BIN}"
                -P "${CMAKE_SOURCE_DIR}/cmake/deploy_mingw_runtime.cmake"
            COMMENT "Copying MinGW runtime DLLs next to ${target_name}"
            VERBATIM)
    endif()
endfunction()

set(PANCAKE_HEADERS
    src/communicator.hpp
    src/config.hpp
    src/coupling.hpp
    src/bush_conduction.hpp
    src/cross_film.hpp
    src/diagnostics.hpp
    src/energy.hpp
    src/equation_of_state.hpp
    src/fbns.hpp
    src/field.hpp
    src/fluid_properties.hpp
    src/film_thickness.hpp
    src/full_film.hpp
    src/fvm.hpp
    src/io.hpp
    src/journal_motion.hpp
    src/linear_system.hpp
    src/mesh.hpp
    src/property_table_io.hpp
    src/reynolds.hpp
    src/utils.hpp)

if(PANCAKE_BUILD_SOLVER)
    # Dependencies
    find_package(MPI REQUIRED)
    if(NOT MPIEXEC_EXECUTABLE)
        find_program(MPIEXEC_EXECUTABLE
            NAMES mpiexec.exe mpiexec
            HINTS
                "$ENV{MSMPI_BIN}"
                "C:/Program Files/Microsoft MPI/Bin"
                "C:/Program Files (x86)/Microsoft SDKs/MPI"
            PATH_SUFFIXES Bin bin)
    endif()
    if(MPIEXEC_EXECUTABLE AND NOT MPIEXEC_NUMPROC_FLAG)
        set(MPIEXEC_NUMPROC_FLAG -n)
    endif()

    find_package(PkgConfig QUIET)
    set(PETSC_TARGET "")
    set(PANCAKE_PETSC_PKG_CONFIG_NAMES
        petsc-dmo
        petsc-smo
        petsc-zmo
        petsc-cmo
        PETSc
        petsc)

    if(PkgConfig_FOUND)
        foreach(petsc_pkg_config_name IN LISTS PANCAKE_PETSC_PKG_CONFIG_NAMES)
            if(NOT PETSC_TARGET)
                pkg_check_modules(PETSC QUIET IMPORTED_TARGET ${petsc_pkg_config_name})
                if(PETSC_FOUND)
                    set(PETSC_TARGET PkgConfig::PETSC)
                    message(STATUS "PETSc pkg-config module: ${petsc_pkg_config_name}")
                endif()
            endif()
        endforeach()
    endif()

    if(PANCAKE_STATIC_SOLVER)
        if(NOT MINGW OR NOT PETSC_FOUND)
            message(FATAL_ERROR "PANCAKE_STATIC_SOLVER needs MinGW and PETSc found by pkg-config")
        endif()
        # pkg-config --static: libpetsc.a and its dependencies in link order.
        add_library(pancake_petsc_static INTERFACE)
        target_include_directories(pancake_petsc_static INTERFACE ${PETSC_STATIC_INCLUDE_DIRS})
        target_compile_options(pancake_petsc_static INTERFACE ${PETSC_STATIC_CFLAGS_OTHER})
        # Static OpenBLAS is built with OpenMP and Fortran: their runtimes go last.
        target_link_libraries(pancake_petsc_static INTERFACE ${PETSC_STATIC_LDFLAGS}
            -lgfortran -lquadmath -lgomp -lpthread)
        set(PETSC_TARGET pancake_petsc_static)
        # Every executable created after this point (solver, tests) links statically.
        add_link_options(-static)
        message(STATUS "Static solver link: ${PETSC_STATIC_LDFLAGS}")
    endif()

    if(NOT PETSC_TARGET)
        set(PETSC_DIR "/usr/lib/petscdir/petsc3.15/x86_64-linux-gnu-real"
            CACHE PATH "PETSc installation directory")
        find_path(PETSC_INCLUDE_DIR petsc.h
            HINTS
                "${PETSC_DIR}/include"
                "${PETSC_DIR}/include/petsc"
                "${PETSC_DIR}/include/petsc/dmo"
                "${PETSC_DIR}/include/petsc/smo"
                "${PETSC_DIR}/include/petsc/zmo"
                "${PETSC_DIR}/include/petsc/cmo"
            REQUIRED)
        find_library(PETSC_LIBRARY
            NAMES petsc_real petsc petsc-dmo petsc-smo petsc-zmo petsc-cmo
            HINTS "${PETSC_DIR}/lib"
            REQUIRED)
        message(STATUS "PETSc include: ${PETSC_INCLUDE_DIR}")
        message(STATUS "PETSc library: ${PETSC_LIBRARY}")
    endif()
    message(STATUS "MPI C++ Compiler: ${MPI_CXX_COMPILER}")

    set(PANCAKE_CORE_SOURCES
        src/command_line.cpp
        src/coupled_cavitation.cpp
        src/r410a.cpp
        src/bush_conduction.cpp
        src/communicator.cpp
        src/coupling.cpp
        src/cross_film.cpp
        src/resolved_cross_film.cpp
        src/diagnostics.cpp
        src/energy.cpp
        src/fbns.cpp
        src/field.cpp
        src/fluid_properties.cpp
        src/film_thickness.cpp
        src/fvm.cpp
        src/gas_transport.cpp
        src/io.cpp
        src/journal_motion.cpp
        src/steady_equilibrium.cpp
        src/linear_system.cpp
        src/mesh.cpp
        src/property_table_io.cpp
        src/reynolds.cpp)

    add_library(pancake_core ${PANCAKE_CORE_SOURCES} ${PANCAKE_HEADERS})
    target_compile_features(pancake_core PUBLIC cxx_std_20)
    target_include_directories(pancake_core PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${PANCAKE_VERSION_DIR})
    target_link_libraries(pancake_core PUBLIC MPI::MPI_CXX)
    if(WIN32)
        target_link_libraries(pancake_core PUBLIC shell32)  # CommandLineToArgvW
    endif()
    if(MINGW)
        target_compile_definitions(pancake_core PUBLIC
            PETSC_FUNCTION_NAME_CXX=__func__
            PETSC_CXX_RESTRICT=__restrict__)
    endif()
    if(PETSC_TARGET)
        target_link_libraries(pancake_core PUBLIC ${PETSC_TARGET})
    else()
        target_include_directories(pancake_core PUBLIC ${PETSC_INCLUDE_DIR})
        target_link_libraries(pancake_core PUBLIC ${PETSC_LIBRARY})
    endif()

    if(MSVC)
        target_compile_options(pancake_core PRIVATE /W4)
    else()
        target_compile_options(pancake_core PRIVATE -Wall -Wextra)
    endif()

    add_executable(pancake src/main.cpp)
    target_link_libraries(pancake PRIVATE pancake_core)
    if(WIN32)
        enable_language(RC)
        target_sources(pancake PRIVATE src/pancake.rc)
        set_source_files_properties(src/pancake.rc PROPERTIES
            INCLUDE_DIRECTORIES ${CMAKE_CURRENT_SOURCE_DIR}/src
            OBJECT_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/pancake.ico")
    endif()
    pancake_copy_default_config(pancake)
    pancake_copy_case_configs(pancake)
    pancake_copy_data_dir(pancake)
    pancake_deploy_mingw_runtime(pancake)

    if(PANCAKE_BUILD_TESTS)
        enable_testing()
        add_subdirectory(tests)
    endif()
    if(PANCAKE_BUILD_BUBBLE)
        add_subdirectory(experimental/bubble)
    endif()
else()
    message(STATUS "PANCAKE_BUILD_SOLVER is OFF; skipping MPI/PETSc solver targets.")
endif()

if(WIN32 AND PANCAKE_BUILD_GUI)
    enable_language(RC)
    include(FetchContent)

    # Dear ImGui (docking branch) + ImPlot, pinned releases fetched at
    # configure time. No system packages, no DLLs - everything is compiled
    # into pancake_gui.exe.
    FetchContent_Declare(imgui
        URL https://github.com/ocornut/imgui/archive/refs/tags/v1.91.9b-docking.zip
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    FetchContent_Declare(implot
        URL https://github.com/epezent/implot/archive/refs/tags/v0.17.zip
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    FetchContent_MakeAvailable(imgui implot)

    add_library(pancake_imgui STATIC
        ${imgui_SOURCE_DIR}/imgui.cpp
        ${imgui_SOURCE_DIR}/imgui_draw.cpp
        ${imgui_SOURCE_DIR}/imgui_tables.cpp
        ${imgui_SOURCE_DIR}/imgui_widgets.cpp
        ${imgui_SOURCE_DIR}/backends/imgui_impl_win32.cpp
        ${imgui_SOURCE_DIR}/backends/imgui_impl_dx11.cpp
        ${implot_SOURCE_DIR}/implot.cpp
        ${implot_SOURCE_DIR}/implot_items.cpp)
    target_compile_features(pancake_imgui PUBLIC cxx_std_20)
    target_include_directories(pancake_imgui PUBLIC
        ${imgui_SOURCE_DIR}
        ${imgui_SOURCE_DIR}/backends
        ${implot_SOURCE_DIR})
    target_compile_definitions(pancake_imgui PUBLIC
        IMGUI_DISABLE_OBSOLETE_FUNCTIONS
        IMGUI_DISABLE_DEMO_WINDOWS
        IMGUI_IMPL_WIN32_DISABLE_GAMEPAD
        UNICODE _UNICODE NOMINMAX)

    # Embedded assets: fonts are converted to C arrays at build time, so the
    # exe reads zero asset files from disk at startup.
    set(PANCAKE_GUI_GENERATED_DIR ${CMAKE_CURRENT_BINARY_DIR}/generated)
    file(MAKE_DIRECTORY ${PANCAKE_GUI_GENERATED_DIR})
    function(pancake_embed_binary input_file symbol header_name)
        add_custom_command(
            OUTPUT ${PANCAKE_GUI_GENERATED_DIR}/${header_name}
            COMMAND ${CMAKE_COMMAND}
                -DEMBED_INPUT=${input_file}
                -DEMBED_OUTPUT=${PANCAKE_GUI_GENERATED_DIR}/${header_name}
                -DEMBED_SYMBOL=${symbol}
                -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/embed_binary.cmake
            DEPENDS ${input_file} ${CMAKE_CURRENT_SOURCE_DIR}/cmake/embed_binary.cmake
            COMMENT "Embedding ${header_name}"
            VERBATIM)
    endfunction()
    pancake_embed_binary(${CMAKE_CURRENT_SOURCE_DIR}/third_party/fonts/Roboto-Regular.ttf
        g_font_roboto_regular embedded_roboto_regular.h)
    pancake_embed_binary(${CMAKE_CURRENT_SOURCE_DIR}/third_party/fonts/Roboto-Medium.ttf
        g_font_roboto_medium embedded_roboto_medium.h)
    pancake_embed_binary(${CMAKE_CURRENT_SOURCE_DIR}/third_party/fonts/JetBrainsMono-Regular.ttf
        g_font_jetbrains_mono embedded_jetbrains_mono.h)

    add_executable(pancake_gui WIN32
        src/gui/main_gui.cpp
        src/gui/gui_app.cpp
        src/gui/run_control.cpp
        # Toolkit-free core (unit-tested in tests/test_gui_case_model.cpp)
        src/gui/case_model.cpp
        src/gui/case_status.cpp
        src/gui/config_text_patch.cpp
        src/gui/estimates.cpp
        src/gui/fluid_library.cpp
        src/gui/key_results.cpp
        src/gui/units.cpp
        # Screens
        src/gui/ui_widgets.cpp
        src/gui/workflow_tree.cpp
        src/gui/panel_geometry.cpp
        src/gui/panel_fluid.cpp
        src/gui/panel_operating.cpp
        src/gui/panel_boundaries.cpp
        src/gui/panel_mesh.cpp
        src/gui/panel_solution.cpp
        src/gui/view_geometry.cpp
        src/gui/view_mesh.cpp
        src/gui/dialog_fluid_library.cpp
        src/gui/onset_plot.cpp
        src/gui/results_window.cpp
        src/gui/results_tabs.cpp
        src/gui/run_monitor.cpp
        src/gui/batch.cpp
        src/gui/case_report.cpp
        src/gui/solver_runner.cpp
        src/gui/results.cpp
        src/gui/exports.cpp
        src/gui/settings.cpp
        src/gui/theme.cpp
        # Shared header-driven property-table loader, so the GUI ingests the same
        # *_table_file CSVs the solver does (for TABLE validation + a load check).
        src/property_table_io.cpp
        src/gui/pancake_gui.rc
        ${PANCAKE_GUI_GENERATED_DIR}/embedded_roboto_regular.h
        ${PANCAKE_GUI_GENERATED_DIR}/embedded_roboto_medium.h
        ${PANCAKE_GUI_GENERATED_DIR}/embedded_jetbrains_mono.h)
    target_compile_features(pancake_gui PRIVATE cxx_std_20)
    target_include_directories(pancake_gui PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}/src/gui
        ${CMAKE_CURRENT_SOURCE_DIR}/third_party/stb
        ${PANCAKE_GUI_GENERATED_DIR}
        ${PANCAKE_VERSION_DIR})
    # windres resolves resource paths relative to its include dirs.
    set_source_files_properties(src/gui/pancake_gui.rc PROPERTIES
        INCLUDE_DIRECTORIES ${CMAKE_CURRENT_SOURCE_DIR}/src
        OBJECT_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/pancake.ico;${CMAKE_CURRENT_SOURCE_DIR}/src/gui/pancake_gui.manifest")
    # The fluid directory (example pair) and example inputs ship next to the GUI.
    add_custom_command(TARGET pancake_gui POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
            "${CMAKE_CURRENT_SOURCE_DIR}/fluids" "$<TARGET_FILE_DIR:pancake_gui>/fluids"
        COMMAND ${CMAKE_COMMAND} -E copy_directory
            "${CMAKE_CURRENT_SOURCE_DIR}/examples" "$<TARGET_FILE_DIR:pancake_gui>/examples"
        COMMENT "Copying fluids/ and examples/ next to pancake_gui"
        VERBATIM)
    target_link_libraries(pancake_gui PRIVATE pancake_imgui
        d3d11 dxgi d3dcompiler dwmapi user32 gdi32 shell32 ole32 comdlg32)

    # Warnings-as-errors for first-party GUI sources only (not third-party).
    if(MSVC)
        target_compile_options(pancake_gui PRIVATE /W4 /WX)
    else()
        target_compile_options(pancake_gui PRIVATE -Wall -Wextra -Werror)
    endif()

    # Single statically linked exe: only Windows-shipped DLLs in the import
    # table (no vcruntime/msvcp, no MinGW runtime DLLs).
    if(MINGW)
        target_link_options(pancake_gui PRIVATE -municode -static)
    elseif(MSVC)
        set_property(TARGET pancake_gui PROPERTY
            MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
        set_property(TARGET pancake_imgui PROPERTY
            MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
    endif()
    # Convenience for local runs; the exe itself does not require these files.
    pancake_copy_default_config(pancake_gui)
    pancake_copy_case_configs(pancake_gui)
    pancake_copy_data_dir(pancake_gui)
elseif(PANCAKE_BUILD_GUI)
    message(STATUS "PANCAKE_BUILD_GUI is ON, but the native GUI is Windows-only.")
endif()
