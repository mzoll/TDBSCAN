
# --- make available GTest
include(FetchContent)
FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest
        GIT_TAG f8d7d77c06936315286eb55f8de22cd23c188571 # release-1.14.0
        #        URL https://github.com/google/googletest/archive/03597a01ee50ed33e9dfd640b249b4be3799d395.zip
        #        DOWNLOAD_EXTRACT_TIMESTAMP true
)
# For Windows: Prevent overriding the parent project's compiler/linker settings
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

# ======================================================
enable_testing()

include(GoogleTest)

add_executable(test_aux
        tdbscan_algo/test_aux.cpp
)
target_link_libraries(test_aux
        PRIVATE tdbscan_algo
        GTest::gtest_main
)
#-----------------------------
add_executable(test_common_defs
        tdbscan_algo/test_common_defs.cpp
)
target_link_libraries(test_common_defs
        PRIVATE tdbscan_algo
        GTest::gtest_main
)
#-----------------------------
add_executable(test_common_blibs
        tdbscan_algo/test_common_blibs.cpp
)
target_link_libraries(test_common_blibs
        PRIVATE tdbscan_algo
        GTest::gtest_main
)

#-----------------------------
add_executable(test_connector
        tdbscan_algo/test_connector.cpp
)
target_link_libraries(test_connector
        PRIVATE tdbscan_algo
        GTest::gtest_main
)

#-----------------------------
add_executable(test_tdbcluster
        tdbscan_algo/test_tdbcluster.cpp
)
target_link_libraries(test_tdbcluster
        PRIVATE tdbscan_algo
        GTest::gtest_main
)
#-----------------------------
add_executable(test_tdbscan_algo
        tdbscan_algo/test_tdbscan_algo.cpp
)
target_link_libraries(test_tdbscan_algo
        PRIVATE tdbscan_algo
        GTest::gtest_main
)
#-----------------------------
add_executable(test_tdbscan_algod
        tdbscan_algo/test_tdbscan_algod.cpp
)
target_link_libraries(test_tdbscan_algod
        PRIVATE tdbscan_algo
        GTest::gtest_main
)

#-----------------------------
add_executable(test_tdbscan_async
        tdbscan_algo/test_tdbscan_async.cpp
)
target_link_libraries(test_tdbscan_async
        PRIVATE tdbscan_algo
        GTest::gtest_main
)


gtest_discover_tests(test_aux)
gtest_discover_tests(test_common_defs)
gtest_discover_tests(test_common_blibs)
gtest_discover_tests(test_connector)
gtest_discover_tests(test_tdbcluster)
gtest_discover_tests(test_tdbscan_algo)
gtest_discover_tests(test_tdbscan_algod)
gtest_discover_tests(test_tdbscan_async)

add_subdirectory(common_clib)
