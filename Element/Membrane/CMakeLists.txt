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
        Axisymmetric/CAX3.cpp
        Axisymmetric/CAX4.cpp
        Axisymmetric/CAX8.cpp
        CSM/CSMQ.cpp
        CSM/CSMQ4.cpp
        CSM/CSMQ8.cpp
        CSM/CSMT3.cpp
        CSM/CSMT6.cpp
        Drilling/Allman.cpp
        Drilling/GCMQ.cpp
        Drilling/GQ12.cpp
        Drilling/SGCMQ.cpp
        Infinite/CINP4.cpp
        Mixed/PS.cpp
        Mixed/QE2.cpp
        Nonlocal/NonlocalCP4.cpp
        PFM/DCP3.cpp
        PFM/DCP4.cpp
        Plane/CP4I.cpp
        Plane/CP3.cpp
        Plane/CP4.cpp
        Plane/CP5.cpp
        Plane/CP6.cpp
        Plane/CP7.cpp
        Plane/CP8.cpp
        Porous/PCPE4DC.cpp
        Porous/PCPE4UC.cpp
        Porous/PCPE8DC.cpp
        Porous/PCPE8UC.cpp
)
