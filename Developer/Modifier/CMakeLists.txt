include(${CMAKE_CURRENT_LIST_DIR}/../Module.cmake)

suanpan_add_developer_module(ModifierExample
        ModifierExample.cpp
        ../../Domain/Group/Group.cpp
        ../../Domain/Node.cpp
        ../../Domain/Tag.cpp
        ../../Element/Element.cpp
        ../../Element/Modifier/Modifier.cpp
        ../../Material/Material.cpp
        ../../Section/Section.cpp
        ../../Include/fmt/src/format.cc
)
