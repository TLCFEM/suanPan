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

include(${CMAKE_CURRENT_LIST_DIR}/../Module.cmake)

suanpan_add_developer_module(ModuleBundle
        ../../Domain/Node.cpp
        ../../Domain/Tag.cpp
        ../../Domain/Group/Group.cpp
        ../../Element/Element.cpp
        ../../Material/Material.cpp
        ../../Section/Section.cpp
        ../Element/ElementExample.cpp
        ../Material/MaterialExample.cpp
        ../Material/ElasticExternal.cpp
        ../Section/SectionExample.cpp
        ../../Include/fmt/src/format.cc
)
