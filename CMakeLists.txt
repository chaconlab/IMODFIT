cmake_minimum_required(VERSION 3.16)

# Ignore compiler/linker flags inherited from the shell (e.g. an active conda
# environment exports CXXFLAGS/LDFLAGS with -march=nocona, -rpath ..., etc.).
# Set -DIMOD_USE_ENV_FLAGS=ON to keep them.
option(IMOD_USE_ENV_FLAGS "Honour CXXFLAGS/CFLAGS/CPPFLAGS/LDFLAGS from the environment" OFF)
if(NOT IMOD_USE_ENV_FLAGS)
  foreach(_v CXXFLAGS CFLAGS CPPFLAGS LDFLAGS)
    unset(ENV{${_v}})
  endforeach()
endif()

# ---------------------------------------------------------------------------
# Flavors
#   IMOD_INTEL : OFF (default) = use the compiler CMake finds (g++), reference
#                BLAS/LAPACK; executables and libraries carry the "_gcc" suffix
#                ON = Intel oneAPI icpx + MKL (-qmkl); no suffix (imodfit_mkl,
#                imorph_mkl for the two fitting tools)
#
# Examples:
#   cmake -B build-gcc                    && cmake --build build-gcc -j
#   cmake -B build-intel -DIMOD_INTEL=ON  && cmake --build build-intel -j
#
# Executables are written to <repo>/bin, static libraries to <build dir>/lib.
# ---------------------------------------------------------------------------
option(IMOD_INTEL "Build with the Intel oneAPI compiler (icpx) and MKL" OFF)
option(IMOD_BUILD_EXTRA_TOOLS
       "Also build the tools that have an old Release_* directory but that the compile*.sh scripts never ran (pdbtool, defprot, pcatool)" OFF)

# The compiler has to be chosen before project() runs the compiler detection.
# Always look for icpx when IMOD_INTEL=ON, even if a compiler is already picked
# (cached CMAKE_CXX_COMPILER or an exported CXX, common under conda): we only
# override when nothing was chosen, and the post-project() check below reports
# a mismatch precisely instead of this lookup being silently skipped.
if(IMOD_INTEL)
  find_program(IMOD_ICPX icpx)
  if(NOT IMOD_ICPX AND NOT CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    message(FATAL_ERROR "IMOD_INTEL=ON needs the Intel oneAPI compiler 'icpx' in PATH. "
                        "Load the oneAPI environment first (e.g. 'source /opt/intel/oneapi/setvars.sh'), "
                        "or pass -DCMAKE_CXX_COMPILER=<path/to/icpx>.")
  endif()
  if(IMOD_ICPX AND NOT CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    set(CMAKE_CXX_COMPILER ${IMOD_ICPX})
  endif()
endif()

project(IMOD VERSION 1.06 LANGUAGES CXX)

# IMODFIT_WERROR=ON turns every compiler warning into an error, chaconlib included (it is
# fetched below, so it gets the flag too). The sources build without a warning under
# gcc 13 with the flags of this file; off by default so a newer compiler that adds a
# warning does not break the build. Verification builds should turn it on.
option(IMODFIT_WERROR "Treat compiler warnings as errors" OFF)
if(IMODFIT_WERROR)
  add_compile_options(-Werror)
endif()

if(IMOD_INTEL AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  message(FATAL_ERROR "IMOD_INTEL=ON needs the Intel oneAPI compiler icpx (compiler id IntelLLVM), "
                      "but CMake is using ${CMAKE_CXX_COMPILER} (${CMAKE_CXX_COMPILER_ID}).")
endif()
# icpx defaults to -fp-model=fast, which reorders floating-point arithmetic and
# changes results; precise keeps the IEEE semantics the gcc build has.
if(IMOD_INTEL)
  add_compile_options(-fp-model=precise)
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# Every optimisation/debug flag is given per target below, mirroring the old
# per-module makefiles. CMake's own per-configuration flags (-O3 -DNDEBUG for
# Release, ...) would add flags the makefiles never had (-DNDEBUG disables assert).
foreach(_cfg RELEASE DEBUG RELWITHDEBINFO MINSIZEREL)
  set(CMAKE_CXX_FLAGS_${_cfg} "")
endforeach()

# One deliberate deviation from the old makefiles: ten GCC modules passed
# -U_FORTIFY_SOURCE (libtools, libpdb Release2_gcc, libvolume, libnma, libnmafit,
# libgausscorr and the imorph/pdb2vol/voltool/rmsd tools). It was not a style
# choice: the fortified strcpy aborted every binary linking libpdb during static
# initialisation, before main (*** buffer overflow detected ***, exit 134), because
# class Element kept its two-character symbol in char sym[2] and strcpy wrote the
# NUL one byte past the array. That overflow is fixed in source instead -- see
# src/libpdb/include/Atomo.h, where sym is char[3] (as are the caller buffers in
# MacroOI.cpp) -- so no target turns fortification off here any more and the GCC
# flavor builds with the distribution's default _FORTIFY_SOURCE. The golden suite
# (tests/golden/check.sh) confirms the fortified build is byte-identical.

# Output layout: executables in <repo>/bin, static libraries in <build dir>/lib
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# The old makefiles embedded no RPATH/RUNPATH: binaries resolved their shared
# libraries purely through the system loader paths. Keep that behaviour.
set(CMAKE_SKIP_BUILD_RPATH ON)

# Name suffix of the GCC flavor (libtools_gcc.a, imode_gcc, ...)
if(IMOD_INTEL)
  set(_sfx "")
else()
  set(_sfx "_gcc")
endif()

set(SRC ${CMAKE_SOURCE_DIR}/src)

# The libraries (libtools, libpdb, libvolume, libnma, libnmafit)
# and the command-line parser (chacon::cli) live in chaconlib, the one copy
# every chaconlab program builds from. It is fetched at configure time and
# compiled here by imod_add_library() with the flags below, so the objects are
# the same as when the sources sat in src/.
#   local checkout instead of the download:
#   cmake -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
set(IMOD_CHACONLIB_TAG "92bef4910e1011fd5d301b812b451e499bd59781" CACHE STRING "chaconlib commit or tag to build against")
include(FetchContent)
FetchContent_Declare(chaconlib
  GIT_REPOSITORY https://github.com/chaconlab/chaconlib.git
  GIT_TAG        ${IMOD_CHACONLIB_TAG})
FetchContent_MakeAvailable(chaconlib)
set(LIBSRC ${CHACONLIB_SRC})

# iMODFIT is iMOD plus volume fitting. Its main program is the same source as
# iMORPH, apps/nmafit/nmafit.cpp in chaconlib, built here with -DFITTING; rmsd,
# pdb2vol, voltool and pdbtool also come from chaconlib's apps/. The IMOD repository builds the
# same sources: the two are sibling applications and neither fetches the other.

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------
# /opt/local is searched last: it is where the old Intel makefiles looked.
set(_extra_lib_dirs  /opt/local/lib)
set(_extra_inc_dirs  /opt/local/include)

find_library(IMOD_ARPACK_LIB NAMES arpack PATHS ${_extra_lib_dirs})
if(NOT IMOD_ARPACK_LIB)
  message(FATAL_ERROR "ARPACK (libarpack) is required. Install it, e.g. "
                      "'sudo apt install libarpack2-dev' (Debian/Ubuntu) or 'conda install arpack', "
                      "or point CMake to it with -DCMAKE_PREFIX_PATH=<prefix> or -DIMOD_ARPACK_LIB=<path/to/libarpack>.")
endif()

if(IMOD_INTEL)
  # LAPACK/BLAS/FFTW come from MKL (-qmkl). fftw3.h is looked up in MKL's FFTW3 wrapper headers.
  find_path(IMOD_FFTW_INCLUDE_DIR fftw3.h
            HINTS $ENV{MKLROOT}/include/fftw $ENV{MKLROOT}/include
            PATHS ${_extra_inc_dirs})
  if(NOT IMOD_FFTW_INCLUDE_DIR)
    set(IMOD_FFTW_INCLUDE_DIR "")   # not fatal: icpx -qmkl may find fftw3.h on its own
  endif()
  set(IMOD_LAPACK_LIBS "")
else()
  # Same link line as the old makefiles: -llapack -lblas (reference LAPACK/BLAS).
  # Fall back to whatever FindLAPACK finds (OpenBLAS, ...) when those two are absent.
  find_library(IMOD_LAPACK_LIB NAMES lapack PATHS ${_extra_lib_dirs})
  find_library(IMOD_BLAS_LIB   NAMES blas   PATHS ${_extra_lib_dirs})
  if(IMOD_LAPACK_LIB AND IMOD_BLAS_LIB)
    set(IMOD_LAPACK_LIBS ${IMOD_LAPACK_LIB} ${IMOD_BLAS_LIB})
  else()
    find_package(LAPACK)
    if(NOT LAPACK_FOUND)
      message(FATAL_ERROR "LAPACK and BLAS are required. Install them, e.g. "
                          "'sudo apt install liblapack-dev libblas-dev' (Debian/Ubuntu), "
                          "or use -DIMOD_INTEL=ON for MKL, or point CMake to them with "
                          "-DCMAKE_PREFIX_PATH=<prefix>.")
    endif()
    set(IMOD_LAPACK_LIBS ${LAPACK_LIBRARIES})
  endif()

  find_library(IMOD_FFTW3F_LIB NAMES fftw3f PATHS ${_extra_lib_dirs})
  find_path(IMOD_FFTW_INCLUDE_DIR fftw3.h PATHS ${_extra_inc_dirs})
  if(NOT IMOD_FFTW3F_LIB OR NOT IMOD_FFTW_INCLUDE_DIR)
    message(FATAL_ERROR "FFTW3 single precision (libfftw3f and fftw3.h) is required. Install it, e.g. "
                        "'sudo apt install libfftw3-dev' (Debian/Ubuntu) or 'conda install fftw', "
                        "or point CMake to it with -DCMAKE_PREFIX_PATH=<prefix>.")
  endif()
endif()
message(STATUS "IMOD: ARPACK ${IMOD_ARPACK_LIB}")
if(NOT IMOD_INTEL)
  message(STATUS "IMOD: LAPACK/BLAS ${IMOD_LAPACK_LIBS}")
  message(STATUS "IMOD: FFTW3F ${IMOD_FFTW3F_LIB} (header ${IMOD_FFTW_INCLUDE_DIR})")
endif()

# Link tail shared by the GCC tools that need ARPACK and LAPACK
set(IMOD_NUMERIC_LIBS ${IMOD_ARPACK_LIB} ${IMOD_LAPACK_LIBS} gfortran)

# ---------------------------------------------------------------------------
# Helpers (one call per module, mirroring one old Release_* directory each)
# ---------------------------------------------------------------------------
# imod_add_library(<target> OUTPUT <file stem> DIR <src subdir> SOURCES <files relative to DIR>
#                  [INCLUDES ...] [DEFINES ...] [OPTIONS ...])
function(imod_add_library target)
  cmake_parse_arguments(A "" "OUTPUT;DIR" "SOURCES;INCLUDES;DEFINES;OPTIONS" ${ARGN})
  list(TRANSFORM A_SOURCES PREPEND ${LIBSRC}/${A_DIR}/)
  add_library(${target} STATIC ${A_SOURCES})
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUTPUT})
  target_include_directories(${target} PRIVATE ${A_INCLUDES})
  if(A_DEFINES)
    target_compile_definitions(${target} PRIVATE ${A_DEFINES})
  endif()
  target_compile_options(${target} PRIVATE ${A_OPTIONS})
endfunction()

# imod_add_tool(<target> OUTPUT <exe name> DIR <src subdir> SOURCES <files relative to DIR>
#               [ROOT <source root, default src/>]
#               [DEFINES ...] [OPTIONS ...] [LINK_OPTIONS ...] [LIBS ...])
# LIBS keep the order given (static libraries: dependents first), as in the old makefiles.
function(imod_add_tool target)
  cmake_parse_arguments(A "" "OUTPUT;DIR;ROOT" "SOURCES;DEFINES;OPTIONS;LINK_OPTIONS;LIBS" ${ARGN})
  if(NOT A_ROOT)
    set(A_ROOT ${SRC})
  endif()
  list(TRANSFORM A_SOURCES PREPEND ${A_ROOT}/${A_DIR}/)
  add_executable(${target} ${A_SOURCES})
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUTPUT})
  target_include_directories(${target} PRIVATE ${SRC} ${LIBSRC})
  if(A_DEFINES)
    target_compile_definitions(${target} PRIVATE ${A_DEFINES})
  endif()
  target_compile_options(${target} PRIVATE ${A_OPTIONS})
  if(A_LINK_OPTIONS)
    target_link_options(${target} PRIVATE ${A_LINK_OPTIONS})
  endif()
  target_link_libraries(${target} PRIVATE ${A_LIBS} chacon::cli)
endfunction()

# ---------------------------------------------------------------------------
# Static libraries
# ---------------------------------------------------------------------------
# Intel optimisation set shared by most modules, from the icc-era Eclipse
# makefiles. Tested with icpx 2026.2.1 and MKL 2026.2.2 (README.md).
set(_I3 -O3 -inline-level=2)

# libtools (src/libtools)
if(IMOD_INTEL)
  set(_o ${_I3})
else()
  set(_o -O2 -Wall -Wextra -fmessage-length=0 -fno-omit-frame-pointer)
endif()
imod_add_library(tools OUTPUT tools${_sfx} DIR libtools
  SOURCES Io.cpp Memstuff.cpp Surface.cpp
  INCLUDES ${LIBSRC}/libtools/include
  OPTIONS ${_o})

# libpdb (src/libpdb), built twice from the same 23 sources:
#   pdb  : with -DVOLUME_INCLUDED (used by the volume/fitting tools)
#   pdb2 : without it (used by the iMOD tools, rmsd, pdbtool)
set(_pdb_sources
  Atomo.cpp Chain.cpp Condition.cpp Fragment.cpp MacroAccess.cpp MacroConst.cpp MacroInfo.cpp
  MacroModif.cpp MacroOI.cpp MacroS.cpp MacroV.cpp Molecule.cpp NAcid.cpp Nucleotide.cpp
  Protein.cpp ResIni.cpp Rotamer.cpp SMol.cpp Segment.cpp atomoperator.cpp container.cpp
  pdbIter.cpp residue.cpp)
if(IMOD_INTEL)
  set(_o_pdb  -g ${_I3})
  set(_o_pdb2 -g ${_I3})
else()
  set(_o_pdb  -O2 -g -Wall -Wextra -fmessage-length=0)
  set(_o_pdb2 -O2 -g -Wall -Wextra -fmessage-length=0)
endif()
imod_add_library(pdb OUTPUT pdb${_sfx} DIR libpdb
  SOURCES ${_pdb_sources}
  INCLUDES ${LIBSRC}/libpdb/include ${LIBSRC}
  DEFINES VOLUME_INCLUDED
  OPTIONS ${_o_pdb})
imod_add_library(pdb2 OUTPUT pdb2${_sfx} DIR libpdb
  SOURCES ${_pdb_sources}
  INCLUDES ${LIBSRC}/libpdb/include ${LIBSRC}
  OPTIONS ${_o_pdb2})

# libvolume (src/libvolume); needs fftw3.h
if(IMOD_INTEL)
  set(_o ${_I3} -qmkl=sequential)
else()
  set(_o -O3 -g -Wall -Wextra -fmessage-length=0 -fPIC)
endif()
imod_add_library(volume OUTPUT volume${_sfx} DIR libvolume
  SOURCES MarchingCubes.cpp ffourier.cpp fkernel.cpp fmask.cpp fmat.cpp fmod.cpp fpad.cpp
          frotate.cpp fsurface.cpp ftransform.cpp fwr.cpp vlmrot.cpp
          vlvoldata.cpp vlvolume.cpp
  INCLUDES ${LIBSRC}/libvolume/include ${IMOD_FFTW_INCLUDE_DIR} ${LIBSRC}
  OPTIONS ${_o})

# libnma (src/libnma)
if(IMOD_INTEL)
  set(_o -g ${_I3})
else()
  set(_o -O3 -g -Wall -Wextra -fmessage-length=0)
endif()
imod_add_library(nma OUTPUT nma${_sfx} DIR libnma
  SOURCES libnma_affine.cpp libnma_cg.cpp libnma_def.cpp libnma_deriv.cpp libnma_diag.cpp
          libnma_hessian.cpp libnma_io.cpp libnma_kinetic.cpp libnma_matrix.cpp libnma_misc.cpp
          libnma_move.cpp libnma_time.cpp
  INCLUDES ${LIBSRC}/libnma/include ${LIBSRC}
  OPTIONS ${_o})

# libnmafit (src/libnmafit)
if(IMOD_INTEL)
  set(_o ${_I3})
else()
  set(_o -O3 -g -Wall -Wextra -fmessage-length=0)
endif()
imod_add_library(nmafit OUTPUT nmafit${_sfx} DIR libnmafit
  SOURCES libnmafit.cpp
  INCLUDES ${LIBSRC}/libnmafit/include ${LIBSRC}
  DEFINES VOLUME_INCLUDED
  OPTIONS ${_o})

# ---------------------------------------------------------------------------
# iMODFIT: chaconlib's apps/nmafit/nmafit.cpp with -DFITTING (selects the iMODFIT
# command-line parser). Without -DFITTING the same source is iMORPH, which the
# IMOD repository builds.
# ---------------------------------------------------------------------------
if(IMOD_INTEL)
  imod_add_tool(imodfit OUTPUT imodfit_mkl ROOT ${CHACONLIB_APPS} DIR nmafit SOURCES nmafit.cpp
    DEFINES VOLUME_INCLUDED FITTING
    OPTIONS ${_I3} -qmkl=sequential
    LINK_OPTIONS -qmkl=sequential -O3
    LIBS rt nma ${IMOD_ARPACK_LIB} nmafit volume pdb tools)
else()
  imod_add_tool(imodfit OUTPUT imodfit_gcc ROOT ${CHACONLIB_APPS} DIR nmafit SOURCES nmafit.cpp
    DEFINES VOLUME_INCLUDED FITTING
    OPTIONS -O2 -g -Wall -Wextra -fmessage-length=0
    LIBS nma ${IMOD_ARPACK_LIB} ${IMOD_LAPACK_LIBS} gfortran
         nmafit volume pdb tools ${IMOD_FFTW3F_LIB} pthread rt)
endif()

# chaconlib's XTC writer, for the --xtc option of nmafit.cpp
target_link_libraries(imodfit PRIVATE chacon::xtc)

# ---------------------------------------------------------------------------
# Volume tools (chaconlib's apps/pdb2vol, apps/voltool) and rmsd (apps/rmsd)
# voltool has no Intel configuration in the old tree, so it is GCC only.
# ---------------------------------------------------------------------------
if(IMOD_INTEL)
  imod_add_tool(pdb2vol OUTPUT pdb2vol ROOT ${CHACONLIB_APPS} DIR pdb2vol SOURCES pdb2vol.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS ${_I3} -qmkl=sequential LINK_OPTIONS -qmkl=sequential -O3
    LIBS volume pdb tools)
  imod_add_tool(rmsd OUTPUT rmsd ROOT ${CHACONLIB_APPS} DIR rmsd SOURCES rmsd.cpp
    OPTIONS -g ${_I3} LINK_OPTIONS -O3
    LIBS pdb2 tools)
else()
  imod_add_tool(pdb2vol OUTPUT pdb2vol_gcc ROOT ${CHACONLIB_APPS} DIR pdb2vol SOURCES pdb2vol.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0
    LIBS volume ${IMOD_FFTW3F_LIB} pdb tools)
  imod_add_tool(voltool OUTPUT voltool_gcc ROOT ${CHACONLIB_APPS} DIR voltool SOURCES voltool.cpp
    DEFINES VOLUME_INCLUDED
    OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0
    LIBS volume ${IMOD_FFTW3F_LIB} pdb tools)
  imod_add_tool(rmsd OUTPUT rmsd_gcc ROOT ${CHACONLIB_APPS} DIR rmsd SOURCES rmsd.cpp
    OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0
    LIBS pdb2 tools)
endif()

# ---------------------------------------------------------------------------
# Optional extras, off by default, as the old compile_imodfit.sh left them out:
#   pdbtool_gcc (GCC) / pdb (Intel): chaconlib's apps/pdb
#   montool (src/montool): model/map tool taken from the sbg tree, which had no
#   build configuration for it; GCC flags are those of voltool, new, not inherited
# ---------------------------------------------------------------------------
if(IMOD_BUILD_EXTRA_TOOLS)
  if(IMOD_INTEL)
    imod_add_tool(pdbtool OUTPUT pdb ROOT ${CHACONLIB_APPS} DIR pdb SOURCES pdb.cpp
      OPTIONS ${_I3} LINK_OPTIONS -O3 LIBS pdb2 tools)
  else()
    imod_add_tool(pdbtool OUTPUT pdbtool_gcc ROOT ${CHACONLIB_APPS} DIR pdb SOURCES pdb.cpp
      OPTIONS -O2 -g -Wall -Wextra -fmessage-length=0
      LIBS pdb2 tools)
    imod_add_tool(montool OUTPUT montool_gcc DIR montool SOURCES montool.cpp
      DEFINES VOLUME_INCLUDED
      OPTIONS -O3 -g -Wall -Wextra -fmessage-length=0
      LIBS nma volume ${IMOD_FFTW3F_LIB} pdb tools ${IMOD_NUMERIC_LIBS})
  endif()
endif()

# ---------------------------------------------------------------------------
# Convenience target: the tools the old compile_imodfit.sh built
# ---------------------------------------------------------------------------
set(_fit_targets tools pdb pdb2 volume nma nmafit imodfit pdb2vol rmsd)
if(NOT IMOD_INTEL)
  list(APPEND _fit_targets voltool)
endif()
add_custom_target(imodfit_all DEPENDS ${_fit_targets})

# ---------------------------------------------------------------------------
# Regression test: the repository's golden-output check against bin/
# (ctest will only see it when tests/golden/check.sh is present).
# ---------------------------------------------------------------------------
enable_testing()
if(EXISTS ${CMAKE_SOURCE_DIR}/tests/golden/check.sh)
  add_test(NAME golden
           COMMAND ${CMAKE_SOURCE_DIR}/tests/golden/check.sh ${CMAKE_BINARY_DIR}/golden)
endif()

# libpdb reads mmCIF and gzip files through chaconlib's libstructio (gemmi);
# every libpdb target this build defines links it (chaconlib REFACTOR.md).
foreach(_t pdb pdb2)
  if(TARGET ${_t})
    target_link_libraries(${_t} PUBLIC chacon::structio)
  endif()
endforeach()
