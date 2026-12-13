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
        Amplitude.cpp
        CustomAmplitude.cpp
        Combine.cpp
        Constant.cpp
        Cosine.cpp
        Decay.cpp
        Linear.cpp
        Modulated.cpp
        Ramp.cpp
        Sine.cpp
        Tabular.cpp
        TabularSpline.cpp
        NZStrongMotion.cpp
)
