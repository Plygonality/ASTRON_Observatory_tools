cmake_minimum_required(VERSION 3.20)
project(achird_radio_kernels LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(PYBIND11_FINDPYTHON ON)
find_package(pybind11 CONFIG REQUIRED)
find_package(OpenMP COMPONENTS CXX)

option(ACHIRD_RADIO_NATIVE "Tune for the build machine (-march=native). Off by default: wheels and containers must stay portable." OFF)

pybind11_add_module(_kernels cpp/kernels.cpp)
if(MSVC)
  target_compile_options(_kernels PRIVATE /utf-8 /W3)
else()
  # -ffast-math is deliberately not used: it breaks NaN handling, and results must be reproducible.
  target_compile_options(_kernels PRIVATE -O3 -fno-math-errno -fno-trapping-math -Wall -Wextra)
  if(ACHIRD_RADIO_NATIVE)
    target_compile_options(_kernels PRIVATE -march=native)
  endif()
endif()
if(OpenMP_CXX_FOUND)
  target_link_libraries(_kernels PRIVATE OpenMP::OpenMP_CXX)
endif()
install(TARGETS _kernels DESTINATION achird_radio)
