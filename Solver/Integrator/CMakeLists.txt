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
        Integrator.cpp
        Explicit/BatheExplicit.cpp
        Explicit/GeneralizedAlphaExplicit.cpp
        Explicit/GERKN.cpp
        Explicit/GSSE.cpp
        Explicit/Tchamwa.cpp
        Implicit/BatheTwoStep.cpp
        Implicit/GeneralizedAlpha.cpp
        Implicit/GSSSS.cpp
        Implicit/LeeNewmark/LeeNewmark.cpp
        Implicit/LeeNewmark/LeeNewmarkBase.cpp
        Implicit/LeeNewmark/LeeNewmarkFull.cpp
        Implicit/LeeNewmark/LeeNewmarkIterative.cpp
        Implicit/Newmark.cpp
        Implicit/NonviscousNewmark.cpp
        Implicit/OALTS.cpp
        Implicit/RayleighNewmark.cpp
        Implicit/UDNewmark.cpp
        Implicit/WilsonPenzienNewmark.cpp
)
