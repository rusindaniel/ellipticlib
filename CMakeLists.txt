cmake_minimum_required(VERSION 3.16)

project(ellipticlib LANGUAGES C)

set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

file(GLOB_RECURSE CORE_SOURCES CONFIGURE_DEPENDS
    ${CMAKE_SOURCE_DIR}/core/*.c
)

add_library(ellipticlib STATIC ${CORE_SOURCES})
add_library(ellipticlib_shared SHARED ${CORE_SOURCES})

set_target_properties(ellipticlib_shared PROPERTIES
    OUTPUT_NAME ellipticlib
)

target_include_directories(ellipticlib PUBLIC
    ${CMAKE_SOURCE_DIR}/lib
)

target_include_directories(ellipticlib_shared PUBLIC
    ${CMAKE_SOURCE_DIR}/lib
)

option(ELLIPTICLIB_BUILD_CLI "Build the ellcli utility" ON)

if(ELLIPTICLIB_BUILD_CLI)
    add_executable(ellcli src/main.c)

    target_link_libraries(ellcli PRIVATE ellipticlib)

    target_include_directories(ellcli PRIVATE
        ${CMAKE_SOURCE_DIR}/lib
    )
endif()