function(suanpan_add_developer_module name)
    add_library(${name} SHARED ${ARGN})

    set_target_properties(${name} PROPERTIES
            LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
    )

    target_compile_definitions(${name} PRIVATE SUANPAN_DLL)

    if (CMAKE_SYSTEM_NAME MATCHES "Darwin") # MAC PLATFORM
        target_link_options(${name} PRIVATE -Wl,-U,_SUANPAN_PRINT)
    endif ()

    target_link_libraries(${name} PRIVATE suanPan)

    install(TARGETS ${name})
endfunction()
