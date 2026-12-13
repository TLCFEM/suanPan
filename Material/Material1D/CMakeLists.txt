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
        Concrete/ConcreteCM.cpp
        Concrete/ConcreteExp.cpp
        Concrete/ConcreteTable.cpp
        Concrete/ConcreteTsai.cpp
        Concrete/NonlinearK4.cpp
        Degradation/CustomStrainDegradation.cpp
        Degradation/CustomStressDegradation.cpp
        Degradation/Degradation.cpp
        Degradation/Dhakal.cpp
        Degradation/TrilinearStrainDegradation.cpp
        Elastic/AsymmElastic1D.cpp
        Elastic/BilinearElastic1D.cpp
        Elastic/CustomElastic1D.cpp
        Elastic/Elastic1D.cpp
        Elastic/MultilinearElastic1D.cpp
        Elastic/PolyElastic1D.cpp
        Elastic/Sinh1D.cpp
        Elastic/Tanh1D.cpp
        Hysteresis/AFC.cpp
        Hysteresis/BilinearOO.cpp
        Hysteresis/BilinearPO.cpp
        Hysteresis/BoucWen.cpp
        Hysteresis/BWBN.cpp
        Hysteresis/ComplexHysteresis.cpp
        Hysteresis/CoulombFriction.cpp
        Hysteresis/Flag.cpp
        Hysteresis/Gap01.cpp
        Hysteresis/MPF.cpp
        Hysteresis/MultilinearOO.cpp
        Hysteresis/MultilinearPO.cpp
        Hysteresis/OriginOriented.cpp
        Hysteresis/PeakOriented.cpp
        Hysteresis/RambergOsgood.cpp
        Hysteresis/SimpleHysteresis.cpp
        Hysteresis/SlipLock.cpp
        Hysteresis/SteelBRB.cpp
        Hysteresis/Trivial.cpp
        Material1D.cpp
        Viscosity/BilinearViscosity.cpp
        Viscosity/CustomViscosity.cpp
        Viscosity/Kelvin.cpp
        Viscosity/Maxwell.cpp
        Viscosity/NonlinearViscosity.cpp
        Viscosity/Nonviscous01.cpp
        Viscosity/Viscosity01.cpp
        Viscosity/Viscosity02.cpp
        vonMises/ArmstrongFrederick1D.cpp
        vonMises/Balloon1D.cpp
        vonMises/Bilinear1D.cpp
        vonMises/BilinearMises1D.cpp
        vonMises/CustomGurson1D.cpp
        vonMises/CustomMises1D.cpp
        vonMises/ExpGurson1D.cpp
        vonMises/ExpMises1D.cpp
        vonMises/MultilinearMises1D.cpp
        vonMises/NonlinearGurson1D.cpp
        vonMises/NonlinearMises1D.cpp
        vonMises/Subloading1D.cpp
        vonMises/VAFCRP1D.cpp
        Wrapper/Parallel.cpp
        Wrapper/Prestrain.cpp
        Wrapper/Sequential.cpp
        Wrapper/Uniaxial.cpp
)
