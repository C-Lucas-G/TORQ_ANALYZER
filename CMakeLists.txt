cmake_minimum_required(VERSION 3.21)

project(TORQ_ANALYZER
    VERSION 1.0.0
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTOUIC ON)
set(CMAKE_AUTORCC ON)

find_package(Qt6 REQUIRED COMPONENTS Widgets Concurrent)

add_executable(TORQ_ANALYZER
    src/main.cpp
    src/mainwindow.cpp
    src/validation.cpp
    src/geometry.cpp
    src/calculations.cpp
    src/numeric.cpp
    src/torsion.cpp
    include/mainwindow.h
    include/validation.h
    include/geometry.h
    include/calculations.h
    include/numeric.h
    include/torsion.h
)

target_include_directories(TORQ_ANALYZER PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

target_link_libraries(TORQ_ANALYZER PRIVATE
    Qt6::Widgets
    Qt6::Concurrent
)

enable_testing()

add_executable(TORQ_ANALYZER_TESTS
    tests/tests.cpp
    src/validation.cpp
    src/geometry.cpp
    src/calculations.cpp
    src/numeric.cpp
    src/torsion.cpp
    include/validation.h
    include/geometry.h
    include/calculations.h
    include/numeric.h
    include/torsion.h
)

target_include_directories(TORQ_ANALYZER_TESTS PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_test(
    NAME TORQ_ANALYZER_TESTS
    COMMAND TORQ_ANALYZER_TESTS
)