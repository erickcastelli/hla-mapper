cmake_minimum_required (VERSION 3.5)
cmake_policy (SET CMP0074 NEW)

# Default install prefix to active Conda environment if available
if(DEFINED ENV{CONDA_PREFIX})
    SET(CMAKE_INSTALL_PREFIX "$ENV{CONDA_PREFIX}")
else()
    SET(CMAKE_INSTALL_PREFIX "/usr/local")
endif()

SET(BUILD_SHARED_LIBS ON)
SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3")

project (hla-mapper)

set(Boost_USE_MULTITHREADED ON)
set(Boost_USE_STATIC_RUNTIME OFF)
# Allow BoostConfig.cmake from Conda so header-only components like 'system' resolve cleanly
set(Boost_NO_BOOST_CMAKE OFF)

find_package(ZLIB REQUIRED)
message(STATUS "ZLIB_INCLUDE   - [${ZLIB_INCLUDE_DIRS}]")
message(STATUS "ZLIB_LIBRARIES - [${ZLIB_LIBRARIES}]")

find_package(Boost 1.70 COMPONENTS program_options regex system iostreams filesystem REQUIRED)
message(STATUS "Boost_LIBRARIES - [${Boost_LIBRARIES}]")
message(STATUS "Boost_INCLUDE   - [${Boost_INCLUDE_DIRS}]")

find_package(OpenMP)

set (CMAKE_CXX_STANDARD 17)
add_executable(hla-mapper external.hpp functions.hpp functions.cpp ThreadPool.hpp main.cpp setup.hpp setup.cpp map.hpp map.cpp preselect.hpp preselect.cpp ncopy.hpp ncopy.cpp genotype.hpp genotype.cpp snp.hpp snp.cpp customize.hpp customize.cpp update.hpp update.cpp)
target_link_libraries(hla-mapper pthread Boost::program_options Boost::regex Boost::system Boost::iostreams Boost::filesystem ${ZLIB_LIBRARIES} OpenMP::OpenMP_CXX)
install(TARGETS hla-mapper DESTINATION bin)