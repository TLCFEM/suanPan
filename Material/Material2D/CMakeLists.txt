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

target_sources(${PROJECT_NAME} PRIVATE
        Concrete21.cpp
        Concrete22.cpp
        DuncanSelig.cpp
        Elastic/AxisymmetricElastic.cpp
        Elastic/Elastic2D.cpp
        Material2D.cpp
        Wrapper/Axisymmetric.cpp
        Wrapper/Laminated.cpp
        Wrapper/PlaneStrain.cpp
        Wrapper/PlaneStress.cpp
        Wrapper/Rebar2D.cpp
        Wrapper/Rotation2D.cpp
)
