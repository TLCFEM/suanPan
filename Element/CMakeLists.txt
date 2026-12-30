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

add_subdirectory(Beam)
add_subdirectory(Cube)
add_subdirectory(Membrane)
add_subdirectory(Modifier)
add_subdirectory(Particle)
add_subdirectory(Patch)
add_subdirectory(Plate)
add_subdirectory(Shell)
add_subdirectory(Special)
add_subdirectory(Truss)
add_subdirectory(Utility)
add_subdirectory(Visualisation)

target_sources(${PROJECT_NAME} PRIVATE
        Element.cpp
        ElementParser.cpp
        ElementTemplate.cpp
        ElementUtility.cpp
        MaterialElement.cpp
        SectionElement.cpp
)
