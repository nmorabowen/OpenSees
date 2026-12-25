target_sources(OPS_SysOfEqnPython
  PRIVATE
    SparsePythonCompressedEigenSOE.cpp
    SparsePythonCompressedEigenSolver.cpp
    SparsePythonCOOEigenSOE.cpp
    SparsePythonCOOEigenSolver.cpp
    SparsePythonEigenCommon.cpp
    SparsePythonEigenFactory.cpp
  PUBLIC
    SparsePythonCompressedEigenSOE.h
    SparsePythonCompressedEigenSolver.h
    SparsePythonCOOEigenSOE.h
    SparsePythonCOOEigenSolver.h
    SparsePythonEigenCommon.h
    SparsePythonEigenFactory.h
)

find_package(Python3 COMPONENTS Development REQUIRED)
# Ladruno: on Linux an extension module takes its Python symbols from the interpreter. Linking libpython
# breaks interpreters that carry it inside (uv, conda): it is missing, or it is a second Python.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_libraries(OPS_SysOfEqnPython PRIVATE Python3::Module)
else()
  target_link_libraries(OPS_SysOfEqnPython PRIVATE Python3::Python)
endif()

