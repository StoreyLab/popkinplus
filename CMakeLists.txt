cmake_minimum_required(VERSION 3.12)
project(popkin+)

# Set C++ Standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Setup L
if(${CMAKE_SYSTEM_NAME} STREQUAL "Linux")
    message(STATUS "Detected Linux system")
elseif(${CMAKE_SYSTEM_NAME} STREQUAL "Darwin")
    message(STATUS "Detected macOS system")
else()
    message(STATUS "Unknown system: ${CMAKE_SYSTEM_NAME}")
endif()

# Setup OpenMP
find_package(OpenMP REQUIRED)
if(OpenMP_FOUND)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        message(STATUS "Using Clang compiler: ${CMAKE_CXX_COMPILER}")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Xclang -fopenmp -O3 -march=native")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
        message(STATUS "Using GCC compiler: ${CMAKE_CXX_COMPILER}")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp -O3 -march=native")
    endif()
endif()

# Include local headers
include_directories(${CMAKE_SOURCE_DIR}/include)

# Source files
file(GLOB SOURCES "src/*.cpp")  # Adjust the path as needed
add_executable(popkin+ ${SOURCES})

# Link LLVM components & OpenMP & OpenBLAS
target_link_libraries(popkin+ PRIVATE OpenMP::OpenMP_CXX)