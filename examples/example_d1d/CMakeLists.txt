
add_executable(exec_tdbscan_d1d)

target_sources(exec_tdbscan_d1d
        PRIVATE
        example_d1d.cpp
)

target_include_directories(exec_tdbscan_d1d
        PRIVATE
        ./include
)

target_link_libraries(exec_tdbscan_d1d
        tdbscan_algo
)

target_compile_features(exec_tdbscan_d1d
    PUBLIC cxx_std_17)

set_target_properties(exec_tdbscan_d1d
    PROPERTIES
        CXX_STANDARD_REQUIRED ON
        CXX_EXTENSIONS OFF
)

# Figure out logging: if available use boost logging
if(USE_BOOST_LOGGING)
    target_compile_definitions(
            exec_tdbscan_d1d
            PRIVATE
            USE_BOOST_LOGGING=1
    )

    target_link_libraries(exec_tdbscan_d1d
            PRIVATE
            Boost::logging
    )
endif()
