include(${CMAKE_CURRENT_LIST_DIR}/../Module.cmake)

suanpan_add_developer_module(MaterialExample
        ElasticExternal.cpp
        MaterialExample.cpp
        ../../Domain/Tag.cpp
        ../../Material/Material.cpp
        ../../Include/fmt/src/format.cc
)
