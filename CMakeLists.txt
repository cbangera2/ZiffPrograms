cmake_minimum_required(VERSION 3.15)

project(ZiffPrograms LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(ZIFFPROGRAMS_BUILD_LEGACY_C
       "Build the original dense C growth program (large default data array)"
       OFF)

set(ZIFF_WARNINGS -Wall -Wextra -Wpedantic)
find_package(Threads REQUIRED)

add_executable(multidperc multidperc.cpp)
target_compile_options(multidperc PRIVATE ${ZIFF_WARNINGS})

add_executable(perconebond perconebond.cpp BinomialTail.h FourTapGen.h GenerationSet.h)
target_compile_options(perconebond PRIVATE ${ZIFF_WARNINGS})
target_link_libraries(perconebond PRIVATE Threads::Threads)

if(ZIFFPROGRAMS_BUILD_LEGACY_C)
    add_executable(perconebondNP22longF perconebondNP22longF.c)
    target_compile_options(perconebondNP22longF PRIVATE -Wall -Wextra -Wpedantic)
    if(UNIX AND NOT APPLE)
        target_link_libraries(perconebondNP22longF PRIVATE m)
    endif()
endif()

enable_testing()
add_executable(core_tests tests/test_core.cpp BinomialTail.h CustomQueue.h FourTapGen.h GenerationSet.h)
target_compile_options(core_tests PRIVATE ${ZIFF_WARNINGS})
add_test(NAME core_tests COMMAND core_tests)
