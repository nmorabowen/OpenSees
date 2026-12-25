target_sources(OPS_SysOfEqnPython
  PRIVATE
    SparsePythonCompressedLinSOE.cpp
    SparsePythonCompressedLinSolver.cpp
    SparsePythonCOOLinSOE.cpp
    SparsePythonCOOLinSolver.cpp
    SparsePythonFactory.cpp
    SparsePythonCommon.cpp
  PUBLIC
    SparsePythonCompressedLinSOE.h
    SparsePythonCompressedLinSolver.h
    SparsePythonCOOLinSOE.h
    SparsePythonCOOLinSolver.h
    SparsePythonCommon.h
    SparsePythonFactory.h
)

find_package(Python3 COMPONENTS Development REQUIRED)
# Ladruno: on Linux an extension module takes its Python symbols from the interpreter. Linking libpython
# breaks interpreters that carry it inside (uv, conda): it is missing, or it is a second Python.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_libraries(OPS_SysOfEqnPython PRIVATE Python3::Module)
else()
  target_link_libraries(OPS_SysOfEqnPython PRIVATE Python3::Python)
endif()

