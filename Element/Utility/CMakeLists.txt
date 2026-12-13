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
        B2DC.cpp
        B2DL.cpp
        B3DC.cpp
        B3DL.cpp
        B3DOSC.cpp
        B3DOSL.cpp
        IGA/BSpline.cpp
        IGA/BSplineSurface.cpp
        IGA/BSplineVolume.cpp
        IGA/NURBS.cpp
        IGA/NURBSSurface.cpp
        IGA/NURBSVolume.cpp
        Orientation.cpp
        T2DC.cpp
        T2DL.cpp
        T3DC.cpp
        T3DL.cpp
)
