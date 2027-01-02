#  Copyright (C) 2017-2027 Theodore Chang
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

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

    install(TARGETS ${name}
            RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
            LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    )
endfunction()
