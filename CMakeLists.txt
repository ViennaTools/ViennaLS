cmake_minimum_required(VERSION 3.20 FATAL_ERROR)
project(
  ViennaLS
  LANGUAGES CXX
  VERSION 5.11.0)

# --------------------------------------------------------------------------------------------------------
# Library options
# --------------------------------------------------------------------------------------------------------

option(VIENNALS_USE_VTK "Build with VTK file support" ON)
option(VIENNALS_VTK_RENDERING "Build with VTK rendering support" ON)

option(VIENNALS_USE_GPU "Enable the CUDA linear solves of the oxidation solvers" OFF)

option(VIENNALS_PRECOMPILE_HEADERS "Build template specialisations for shorter compile times" OFF)
option(VIENNALS_STATIC_BUILD "Build dependencies as static libraries" OFF)
option(VIENNALS_ENABLE_SANITIZER "Enable Sanitizers" OFF)

option(VIENNALS_VTK_PYTHON_LIBS "Build against shared libraries shipped by VTKs Python library" OFF)
option(VIENNALS_PACKAGE_PYTHON "Build python bindings with intent to publish wheel" OFF)
option(VIENNALS_BUILD_PYTHON "Build python bindings" OFF)

option(VIENNALS_BUILD_EXAMPLES "Build examples" OFF)
option(VIENNALS_BUILD_TESTS "Build tests" OFF)

# --------------------------------------------------------------------------------------------------------
# Global CMake Configuration
# └ See: https://github.com/ViennaTools/ViennaPS/blob/c76e371817a797dfe2800691f00cb93317b731fa/CMakeLists.txt#L30
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_VTK_PYTHON_LIBS AND VIENNALS_PACKAGE_PYTHON)
  message(
    STATUS "[ViennaLS] Disabling `VIENNALS_PACKAGE_PYTHON` in favor of `VIENNALS_VTK_PYTHON_LIBS`")
  set(VIENNALS_PACKAGE_PYTHON OFF)
endif()

if(VIENNALS_PACKAGE_PYTHON)
  message(
    STATUS
      "[ViennaLS] Using remote VTK due to 'VIENNALS_PACKAGE_PYTHON', the build will take a long time!"
  )

  # CIBUILDWHEEL is absolutely cursed and won't work when this is turned on.
  # I don't know why...
  if(NOT VIENNALS_IS_CI)
    set(CPM_DOWNLOAD_ALL ON)
  endif()

  set(VIENNALS_BUILD_PYTHON ON)
endif()

if(VIENNALS_BUILD_PYTHON)
  set(CMAKE_PLATFORM_NO_VERSIONED_SONAME ON)
endif()

if(MSVC)
  if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.30)
    set(OpenMP_RUNTIME_MSVC
        "llvm"
        CACHE STRING "MSVC OpenMP runtime selected for FindOpenMP" FORCE)
  else()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -openmp:llvm")
  endif()

  add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:/bigobj>")
endif()

# Reduce wheel size when packaging Python wheels.
# These flags are set before dependencies are added, so VTK is built with them too.
if(MSVC AND VIENNALS_PACKAGE_PYTHON)
  string(APPEND CMAKE_C_FLAGS_RELEASE " /O2 /Gy /Gw")
  string(APPEND CMAKE_CXX_FLAGS_RELEASE " /O2 /Gy /Gw")
  string(APPEND CMAKE_MODULE_LINKER_FLAGS_RELEASE " /OPT:REF /OPT:ICF")
  string(APPEND CMAKE_SHARED_LINKER_FLAGS_RELEASE " /OPT:REF /OPT:ICF")
  string(APPEND CMAKE_EXE_LINKER_FLAGS_RELEASE " /OPT:REF /OPT:ICF")
endif()

if((CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang") AND VIENNALS_PACKAGE_PYTHON)
  string(APPEND CMAKE_C_FLAGS_RELEASE " -O3 -DNDEBUG -ffunction-sections -fdata-sections")
  string(APPEND CMAKE_CXX_FLAGS_RELEASE " -O3 -DNDEBUG -ffunction-sections -fdata-sections")
  if(APPLE)
    string(APPEND CMAKE_MODULE_LINKER_FLAGS_RELEASE " -Wl,-dead_strip")
    string(APPEND CMAKE_SHARED_LINKER_FLAGS_RELEASE " -Wl,-dead_strip")
  else()
    string(APPEND CMAKE_MODULE_LINKER_FLAGS_RELEASE " -Wl,--gc-sections")
    string(APPEND CMAKE_SHARED_LINKER_FLAGS_RELEASE " -Wl,--gc-sections")
  endif()
endif()

# --------------------------------------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_BUILD_PYTHON)
  message(STATUS "[ViennaLS] Using VTK for python bindings")
  set(VIENNALS_USE_VTK ON)
endif()

if(VIENNALS_STATIC_BUILD)
  message(STATUS "[ViennaLS] Enabling precompiled headers for static build")
  set(VIENNALS_PRECOMPILE_HEADERS ON)
  set(BUILD_SHARED_LIBS OFF)
endif()

# --------------------------------------------------------------------------------------------------------
# Setup Library
# --------------------------------------------------------------------------------------------------------

add_library(${PROJECT_NAME} INTERFACE)

target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_17)
set_target_properties(
  ${PROJECT_NAME}
  PROPERTIES CXX_STANDARD 17
             CXX_EXTENSIONS OFF
             CXX_STANDARD_REQUIRED ON)

if(MSVC)
  # https://learn.microsoft.com/cpp/c-runtime-library/math-constants
  # TODO: In case C++20 is adpoted any time soon: https://cppreference.com/w/cpp/numeric/constants
  target_compile_definitions(${PROJECT_NAME} INTERFACE _USE_MATH_DEFINES=1)
endif()

# --------------------------------------------------------------------------------------------------------
# GPU support (CUDA Runtime, no OptiX)
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_USE_GPU)
  enable_language(CUDA)
  get_filename_component(_VIENNALS_CUDA_COMPILER_REAL "${CMAKE_CUDA_COMPILER}" REALPATH)
  get_filename_component(_VIENNALS_CUDA_COMPILER_BIN "${_VIENNALS_CUDA_COMPILER_REAL}" DIRECTORY)
  get_filename_component(_VIENNALS_CUDA_COMPILER_ROOT "${_VIENNALS_CUDA_COMPILER_BIN}" DIRECTORY)
  if(CMAKE_CUDA_COMPILER AND NOT DEFINED CUDAToolkit_ROOT)
    set(CUDAToolkit_ROOT
        "${_VIENNALS_CUDA_COMPILER_ROOT}"
        CACHE PATH "CUDA Toolkit root used by ViennaLS")
  endif()
  find_package(CUDAToolkit REQUIRED)

  if(CUDAToolkit_NVCC_EXECUTABLE)
    get_filename_component(_VIENNALS_CUDATOOLKIT_NVCC_REAL "${CUDAToolkit_NVCC_EXECUTABLE}"
                           REALPATH)
    if(NOT _VIENNALS_CUDATOOLKIT_NVCC_REAL STREQUAL _VIENNALS_CUDA_COMPILER_REAL)
      message(
        FATAL_ERROR
          "[ViennaLS] CUDA compiler/toolkit mismatch:\n"
          "  CMAKE_CUDA_COMPILER=${CMAKE_CUDA_COMPILER}\n"
          "  CUDAToolkit_NVCC_EXECUTABLE=${CUDAToolkit_NVCC_EXECUTABLE}\n"
          "Use a fresh build directory or pass -DCUDAToolkit_ROOT=${_VIENNALS_CUDA_COMPILER_ROOT} "
          "so CUDAToolkit matches the selected CUDA compiler.")
    endif()
  endif()

  if(NOT TARGET CUDA::cusparse)
    message(
      WARNING
        "[ViennaLS] cuSPARSE not found in CUDA ${CUDAToolkit_VERSION}; disabling the GPU solvers.")
  else()
    # Compile the CUDA code into a SHARED library so that consuming .cpp files
    # (compiled by g++) never see it, and — just as importantly — so that this
    # is the *only* binary linking CUDA.
    #
    # It is deliberately not linked into ViennaLS. ViennaLS opens it lazily with
    # dlopen() at first use (see lsOxidationGpuInterface.hpp). Linking it
    # would put DT_NEEDED entries for libcudart/libcusparse onto every consumer,
    # and the dynamic loader would then refuse to load ViennaLS at all on a
    # machine with no CUDA runtime — which is what broke the 5.8.3 PyPI wheel.
    add_library(ViennaLS_GPU SHARED ${PROJECT_SOURCE_DIR}/gpu/lsOxidationGpu.cu)

    target_compile_definitions(ViennaLS_GPU PRIVATE VIENNALS_GPU_BICGSTAB=1)

    target_include_directories(ViennaLS_GPU PRIVATE ${PROJECT_SOURCE_DIR}/include/viennals
                                                    ${CUDAToolkit_INCLUDE_DIRS})

    set_target_properties(ViennaLS_GPU PROPERTIES CUDA_SEPARABLE_COMPILATION OFF
                                                  POSITION_INDEPENDENT_CODE ON)

    target_link_libraries(ViennaLS_GPU PRIVATE CUDA::cudart CUDA::cusparse)

    # A locally built library has to find the CUDA runtime, which often lives
    # outside the default loader search path (e.g. /usr/local/cuda/lib64).
    # Wheel builds skip this: auditwheel rewrites RPATHs, and a build-machine
    # path baked into a redistributable wheel would be meaningless anyway.
    if(UNIX
       AND NOT APPLE
       AND NOT VIENNALS_PACKAGE_PYTHON)
      set(_VIENNALS_CUDA_RPATHS)
      foreach(_VIENNALS_CUDA_TARGET CUDA::cudart CUDA::cusparse)
        get_target_property(_VIENNALS_CUDA_LIBRARY ${_VIENNALS_CUDA_TARGET} IMPORTED_LOCATION)
        if(_VIENNALS_CUDA_LIBRARY)
          get_filename_component(_VIENNALS_CUDA_LIBRARY_DIR "${_VIENNALS_CUDA_LIBRARY}" DIRECTORY)
          list(APPEND _VIENNALS_CUDA_RPATHS "${_VIENNALS_CUDA_LIBRARY_DIR}")
        endif()
      endforeach()
      list(REMOVE_DUPLICATES _VIENNALS_CUDA_RPATHS)
      set_target_properties(ViennaLS_GPU PROPERTIES BUILD_RPATH "${_VIENNALS_CUDA_RPATHS}"
                                                    INSTALL_RPATH "${_VIENNALS_CUDA_RPATHS}")
    endif()

    # Expose only the define to downstream targets — never the GPU library and
    # never the CUDA include dirs. The dispatch layer needs nothing from the
    # CUDA headers; it talks to ViennaLS_GPU through the plain C ABI in
    # lsOxidationGpuAbi.hpp. Consumers do need the dl functions.
    target_compile_definitions(${PROJECT_NAME} INTERFACE VIENNALS_GPU_BICGSTAB=1)
    target_link_libraries(${PROJECT_NAME} INTERFACE ${CMAKE_DL_LIBS})

    # Nothing links it, so it needs an explicit install rule. Not exported:
    # that would put it back on consumers' link lines. Python builds install
    # it into the package directory instead (python/CMakeLists.txt).
    if(NOT VIENNALS_BUILD_PYTHON)
      install(
        TARGETS ViennaLS_GPU
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
    endif()

    message(STATUS "[ViennaLS] GPU solvers enabled (CUDA ${CUDAToolkit_VERSION}, "
                   "loaded at runtime)")
  endif()
endif()

# --------------------------------------------------------------------------------------------------------
# Include directories
# --------------------------------------------------------------------------------------------------------

# Generate version header
configure_file("${PROJECT_SOURCE_DIR}/cmake/lsVersion.hpp.in"
               "${PROJECT_SOURCE_DIR}/include/viennals/lsVersion.hpp" @ONLY)

target_include_directories(
  ${PROJECT_NAME} INTERFACE $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include/viennals>
                            $<INSTALL_INTERFACE:include/viennals-${PROJECT_VERSION}>)

# --------------------------------------------------------------------------------------------------------
# Setup Dependencies
# --------------------------------------------------------------------------------------------------------

include(cmake/cpm.cmake)
include(cmake/vtk.cmake)

CPMAddPackage(
  NAME ViennaCore
  VERSION 2.2.1
  GIT_REPOSITORY "https://github.com/ViennaTools/ViennaCore"
  OPTIONS "VIENNACORE_FORMAT_EXCLUDE build/"
  EXCLUDE_FROM_ALL ${VIENNALS_BUILD_PYTHON})

CPMAddPackage(
  NAME PackageProject
  VERSION 1.13.0
  GIT_REPOSITORY "https://github.com/TheLartians/PackageProject.cmake"
  EXCLUDE_FROM_ALL ${VIENNALS_BUILD_PYTHON})

CPMFindPackage(
  NAME ViennaHRLE
  VERSION 1.1.2
  GIT_REPOSITORY "https://github.com/ViennaTools/ViennaHRLE"
  EXCLUDE_FROM_ALL ${VIENNALS_BUILD_PYTHON})

# # Use local ViennaHRLE with interior point support
# add_subdirectory(../ViennaHRLE ViennaHRLE.build)

target_link_libraries(${PROJECT_NAME} INTERFACE ViennaHRLE ViennaCore)

# Eigen and AMGCL (header-only): the coupled velocity-pressure system of the
# oxidation mechanics (lsOxidationDeformation.hpp) is solved with a sparse LU
# (Eigen) in 2-D and with AMGCL in 3-D; the oxidant diffusion system
# (lsOxidationDiffusion.hpp) with AMGCL on the CPU.
CPMAddPackage(
  NAME Eigen3
  VERSION 3.4.0
  URL "https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz"
  DOWNLOAD_ONLY YES)

CPMAddPackage(
  NAME amgcl
  VERSION 1.4.4
  URL "https://github.com/ddemidov/amgcl/archive/refs/tags/1.4.4.tar.gz"
  DOWNLOAD_ONLY YES)

target_include_directories(
  ${PROJECT_NAME} SYSTEM
  INTERFACE $<BUILD_INTERFACE:${Eigen3_SOURCE_DIR}> $<BUILD_INTERFACE:${amgcl_SOURCE_DIR}>
            $<INSTALL_INTERFACE:include/viennals-${PROJECT_VERSION}/external>)

# The GPU library (gpu/lsOxidationGpu.cu) uses AMGCL's CUDA backend, which
# builds the AMG hierarchies on the host: OpenMP. The flag goes to nvcc's host
# compiler, which need not be CMAKE_CXX_COMPILER (clang's -fopenmp=libomp
# breaks a gcc host).
if(TARGET ViennaLS_GPU)
  find_package(OpenMP REQUIRED)
  if(MSVC)
    set(_VIENNALS_GPU_OPENMP_FLAG /openmp)
  else()
    set(_VIENNALS_GPU_OPENMP_FLAG -fopenmp)
  endif()
  target_include_directories(ViennaLS_GPU SYSTEM PRIVATE ${amgcl_SOURCE_DIR})
  target_compile_options(
    ViennaLS_GPU PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=${_VIENNALS_GPU_OPENMP_FLAG}>)
  target_link_libraries(ViennaLS_GPU PRIVATE OpenMP::OpenMP_CXX)
endif()

if(VIENNALS_USE_VTK AND VIENNALS_VTK_PYTHON_LIBS)
  import_vtk_python()
  target_link_libraries(${PROJECT_NAME} INTERFACE VTK::PythonLibs)
elseif(VIENNALS_USE_VTK)
  enable_language(C)

  # Python builds return before the install rules below and keep the VTK SDK
  # out of the wheels. Other builds install the bundled VTK, since the exported
  # ViennaLS target links it.
  if(VIENNALS_BUILD_PYTHON)
    set(_VIENNALS_VTK_INSTALL_SDK OFF)
  else()
    set(_VIENNALS_VTK_INSTALL_SDK ON)
  endif()

  # Common VTK build options
  set(VTK_OPTIONS
      "BUILD_SHARED_LIBS OFF"
      "VTK_INSTALL_SDK ${_VIENNALS_VTK_INSTALL_SDK}"
      "VTK_BUILD_TESTING OFF"
      "BUILD_TESTING OFF"
      "VTK_BUILD_ALL_MODULES OFF"
      "VTK_ENABLE_REMOTE_MODULES OFF"
      "VTK_LEGACY_REMOVE ON"
      # VTK threading backend.
      # OpenMP gives full parallelism on all platforms. On MSVC, CMake may still
      # report an old OpenMP spec date, but OpenMP_RUNTIME_MSVC=llvm selects the LLVM runtime.
      # makes LLVM OpenMP 5.0 the actual runtime — the cmake atomics warning is
      #
      # STDThread is intentionally kept OFF.  vtkSMPToolsImpl.txx declares the
      # explicit specialisation of IsParallelScope() for STDThread, but
      # vtkSMPToolsAPI.cxx only includes vtkSMPToolsImpl.h — it never sees that
      # declaration.  GCC/Clang resolve this via COMDAT weak/strong symbols;
      # MSVC emits an import reference that the linker cannot satisfy, producing
      # LNK2001 for vtkSMPToolsImpl<1>::IsParallelScope.
      "VTK_SMP_IMPLEMENTATION_TYPE OpenMP"
      "VTK_SMP_ENABLE_STDTHREAD OFF"
      "VTK_SMP_ENABLE_OPENMP ON"
      "VTK_SMP_ENABLE_TBB OFF"
      # Keep the build small, but do not hard-forbid dependency resolution.
      "VTK_GROUP_ENABLE_Rendering DONT_WANT"
      "VTK_GROUP_ENABLE_Imaging DONT_WANT"
      "VTK_GROUP_ENABLE_Views DONT_WANT"
      "VTK_GROUP_ENABLE_Web DONT_WANT"
      # These should stay hard-disabled for wheels.
      "VTK_GROUP_ENABLE_Qt NO"
      "VTK_GROUP_ENABLE_MPI NO"
      # No VTK Python wrapping; ViennaLS uses pybind11.
      "VTK_ENABLE_WRAPPING NO"
      # Avoid optional geospatial/projection dependency.
      "VTK_MODULE_ENABLE_VTK_libproj NO"
      # Required VTK core/IO/filter modules.
      "VTK_MODULE_ENABLE_VTK_CommonExecutionModel YES"
      "VTK_MODULE_ENABLE_VTK_CommonMisc YES"
      "VTK_MODULE_ENABLE_VTK_CommonSystem YES"
      "VTK_MODULE_ENABLE_VTK_CommonMath YES"
      "VTK_MODULE_ENABLE_VTK_CommonCore YES"
      "VTK_MODULE_ENABLE_VTK_CommonTransforms YES"
      "VTK_MODULE_ENABLE_VTK_CommonComputationalGeometry YES"
      "VTK_MODULE_ENABLE_VTK_IOCore YES"
      "VTK_MODULE_ENABLE_VTK_IOXMLParser YES"
      "VTK_MODULE_ENABLE_VTK_IOXML YES"
      "VTK_MODULE_ENABLE_VTK_FiltersCore YES"
      "VTK_MODULE_ENABLE_VTK_FiltersGeneral YES"
      "VTK_MODULE_ENABLE_VTK_FiltersGeometry YES"
      "VTK_GROUP_ENABLE_Parallel DONT_WANT"
      "VTK_MODULE_ENABLE_VTK_ParallelDIY DONT_WANT"
      "VTK_MODULE_ENABLE_VTK_ParallelCore DONT_WANT")

  if(VIENNALS_VTK_RENDERING)
    list(
      APPEND
      VTK_OPTIONS
      "VTK_MODULE_ENABLE_VTK_RenderingCore YES"
      "VTK_MODULE_ENABLE_VTK_RenderingOpenGL2 YES"
      "VTK_MODULE_ENABLE_VTK_RenderingUI YES"
      "VTK_MODULE_ENABLE_VTK_InteractionStyle YES"
      "VTK_MODULE_ENABLE_VTK_RenderingFreeType YES"
      "VTK_MODULE_ENABLE_VTK_IOImage YES"
      "VTK_MODULE_ENABLE_VTK_RenderingAnnotation YES")
  endif()

  # macOS-specific adds
  if(APPLE)
    list(APPEND VTK_OPTIONS "VTK_MODULE_USE_EXTERNAL_VTK_png ON"
         "VTK_MODULE_USE_EXTERNAL_VTK_zlib ON")
  endif()
  # Guarantee STDTHREAD stays OFF even if VTK's option() fires before CPM's
  # cache entry is written.  See comment in VTK_OPTIONS above for why this
  # matters on MSVC.
  # Guarantee VTK uses OpenMP SMP for package builds.
  set(VTK_SMP_IMPLEMENTATION_TYPE
      "OpenMP"
      CACHE STRING "" FORCE)
  set(VTK_SMP_ENABLE_STDTHREAD
      OFF
      CACHE BOOL "" FORCE)
  set(VTK_SMP_ENABLE_OPENMP
      ON
      CACHE BOOL "" FORCE)
  set(VTK_SMP_ENABLE_TBB
      OFF
      CACHE BOOL "" FORCE)

  set(_VIENNALS_REUSE_EXISTING_VTK FALSE)
  if(TARGET VTK::CommonCore)
    set(_VIENNALS_REUSE_EXISTING_VTK TRUE)
    set(VTK_FOUND TRUE)
  elseif(NOT VIENNALS_PACKAGE_PYTHON)
    find_package(VTK 9.0.0 QUIET)
  endif()

  if(_VIENNALS_REUSE_EXISTING_VTK)
    if(DEFINED VTK_VERSION)
      message(STATUS "[ViennaLS] Reusing existing VTK targets ${VTK_VERSION}")
    else()
      message(STATUS "[ViennaLS] Reusing existing VTK targets")
    endif()
  elseif(VTK_FOUND)
    message(STATUS "[ViennaLS] Using system VTK ${VTK_VERSION}")
  else()
    message(STATUS "[ViennaLS] Using bundled VTK v9.3.1")

    # Apply CPM-style options manually because DOWNLOAD_ONLY does not configure VTK.
    foreach(_vtk_option IN LISTS VTK_OPTIONS)
      if(_vtk_option MATCHES "^([^ ]+) +(.*)$")
        set("${CMAKE_MATCH_1}"
            "${CMAKE_MATCH_2}"
            CACHE STRING "" FORCE)
      else()
        message(FATAL_ERROR "[ViennaLS] Invalid VTK option: ${_vtk_option}")
      endif()
    endforeach()

    CPMAddPackage(
      NAME VTK
      GIT_TAG v9.3.1
      GIT_REPOSITORY "https://gitlab.kitware.com/vtk/vtk"
      DOWNLOAD_ONLY YES)

    if(VTK_ADDED)
      viennals_patch_vtk_msvc_stdext("${VTK_SOURCE_DIR}")
      viennals_patch_vtk_openmp_nested("${VTK_SOURCE_DIR}")

      if(VIENNALS_BUILD_PYTHON)
        add_subdirectory("${VTK_SOURCE_DIR}" "${VTK_BINARY_DIR}" EXCLUDE_FROM_ALL)
      else()
        # Without a package name, VTK names its installed targets files after
        # the top-level project, and the installed VTK config then misses
        # VTK-targets.cmake. VTK takes the package name only together with its
        # CMake destination, which is set to the default of VTK 9.3.
        include(GNUInstallDirs)
        set(vtk_cmake_destination "${CMAKE_INSTALL_LIBDIR}/cmake/vtk-9.3")
        set(vtk_target_package PACKAGE VTK)
        add_subdirectory("${VTK_SOURCE_DIR}" "${VTK_BINARY_DIR}")
        unset(vtk_cmake_destination)
        unset(vtk_target_package)
      endif()
    endif()
  endif()

  message(STATUS "[ViennaLS] VTK_SMP_IMPLEMENTATION_TYPE=${VTK_SMP_IMPLEMENTATION_TYPE}")
  message(STATUS "[ViennaLS] VTK_SMP_ENABLE_OPENMP=${VTK_SMP_ENABLE_OPENMP}")
  message(STATUS "[ViennaLS] VTK_SMP_ENABLE_STDTHREAD=${VTK_SMP_ENABLE_STDTHREAD}")
  message(STATUS "[ViennaLS] VTK_SMP_ENABLE_TBB=${VTK_SMP_ENABLE_TBB}")

  target_compile_definitions(${PROJECT_NAME} INTERFACE VIENNALS_USE_VTK=1)

  set(VTK_LIBRARIES
      VTK::CommonExecutionModel
      VTK::CommonMisc
      VTK::CommonSystem
      VTK::CommonMath
      VTK::CommonCore
      VTK::CommonTransforms
      VTK::CommonComputationalGeometry
      VTK::IOCore
      VTK::IOXMLParser
      VTK::IOXML
      VTK::FiltersCore
      VTK::FiltersGeneral
      VTK::FiltersGeometry)
  if(VIENNALS_VTK_RENDERING)
    list(
      APPEND
      VTK_LIBRARIES
      VTK::RenderingCore
      VTK::RenderingOpenGL2
      VTK::InteractionStyle
      VTK::RenderingUI
      VTK::RenderingFreeType
      VTK::RenderingAnnotation
      VTK::IOImage)
    target_compile_definitions(${PROJECT_NAME} INTERFACE VIENNALS_VTK_RENDERING=1)
  endif()
  target_link_libraries(${PROJECT_NAME} INTERFACE ${VTK_LIBRARIES})
endif()

# --------------------------------------------------------------------------------------------------------
# Setup Sanitizer
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_ENABLE_SANITIZER)
  viennacore_enable_sanitizer()
endif()

# --------------------------------------------------------------------------------------------------------
# Setup Shared/Static Library
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_PRECOMPILE_HEADERS)
  set(VIENNALS_LINKAGE SHARED)

  if(VIENNALS_STATIC_BUILD)
    set(VIENNALS_LINKAGE STATIC)
  endif()

  set(LIB_NAME "viennals")
  add_library(${LIB_NAME} ${VIENNALS_LINKAGE})

  target_link_libraries(${LIB_NAME} PRIVATE ${PROJECT_NAME})
  target_compile_definitions(${LIB_NAME} PRIVATE VIENNALS_USE_PRECOMPILED)
  target_sources(${LIB_NAME} PRIVATE "lib/specialisations.cpp")

  set_target_properties(
    ${LIB_NAME}
    PROPERTIES VERSION ${PROJECT_VERSION} # full x.y.z appears in filename
               SOVERSION ${PROJECT_VERSION_MAJOR} # major version for SONAME
               WINDOWS_EXPORT_ALL_SYMBOLS ON)

  target_link_libraries(${PROJECT_NAME} INTERFACE ${LIB_NAME})
  target_compile_definitions(${PROJECT_NAME} INTERFACE VIENNALS_USE_PRECOMPILED)

  install(
    TARGETS ${LIB_NAME}
    EXPORT ViennaLSTargets
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin)
endif()

# --------------------------------------------------------------------------------------------------------
# Setup Examples
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_BUILD_EXAMPLES)
  message(STATUS "[ViennaLS] Building Examples")
  add_subdirectory(examples)
endif()

# --------------------------------------------------------------------------------------------------------
# Setup Tests
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_BUILD_TESTS)
  message(STATUS "[ViennaLS] Building Tests")

  enable_testing()
  add_subdirectory(tests)
endif()

# --------------------------------------------------------------------------------------------------------
# Setup Python Bindings
# --------------------------------------------------------------------------------------------------------

if(VIENNALS_BUILD_PYTHON)
  message(STATUS "[ViennaLS] Building Python Bindings")
  add_subdirectory(python)
  return()
endif()

# --------------------------------------------------------------------------------------------------------
# Install Target
# --------------------------------------------------------------------------------------------------------

install(DIRECTORY "${Eigen3_SOURCE_DIR}/Eigen" "${amgcl_SOURCE_DIR}/amgcl"
        DESTINATION include/viennals-${PROJECT_VERSION}/external)

set(VIENNALS_DEPENDENCIES "ViennaHRLE;ViennaCore")
if(VIENNALS_USE_VTK)
  list(APPEND VIENNALS_DEPENDENCIES "VTK")
endif()

packageProject(
  NAME ${PROJECT_NAME} NAMESPACE ViennaTools
  VERSION ${PROJECT_VERSION}
  BINARY_DIR ${PROJECT_BINARY_DIR}
  INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include/viennals
  INCLUDE_DESTINATION include/viennals-${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
  DEPENDENCIES ${VIENNALS_DEPENDENCIES})
