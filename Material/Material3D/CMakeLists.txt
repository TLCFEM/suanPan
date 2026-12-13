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
        Clay/CamClay/BilinearCC.cpp
        Clay/CamClay/CustomCC.cpp
        Clay/CamClay/ExpCC.cpp
        Clay/CamClay/NonlinearCamClay.cpp
        Clay/CamClay/ParabolicCC.cpp
        Concrete/CDP.cpp
        Concrete/CDPM2.cpp
        Concrete/CustomCDP.cpp
        Concrete/NonlinearCDP.cpp
        Concrete/Rebar3D.cpp
        Concrete/TableCDP.cpp
        Damage/IsotropicDamage.cpp
        Damage/LinearDamage.cpp
        DruckerPrager/BilinearDP.cpp
        DruckerPrager/CustomDP.cpp
        DruckerPrager/ExpDP.cpp
        DruckerPrager/NonlinearDruckerPrager.cpp
        Elastic/BlatzKo.cpp
        Elastic/IsotropicElastic3D.cpp
        Elastic/IsotropicNonlinearElastic3D.cpp
        Elastic/MooneyRivlin.cpp
        Elastic/NLE3D01.cpp
        Elastic/OrthotropicElastic3D.cpp
        Elastic/Yeoh.cpp
        Material3D.cpp
        Nonlocal/NonlocalBilinearJ2.cpp
        Nonlocal/NonlocalIsotropicElastic3D.cpp
        Orthotropic/CustomOrthotropic.cpp
        Orthotropic/NonlinearOrthotropic.cpp
        Orthotropic/TimberPD.cpp
        Orthotropic/YLD0418P.cpp
        Sand/DafaliasManzari.cpp
        Sand/PM4Sand.cpp
        Sand/SimpleSand.cpp
        vonMises/ArmstrongFrederick.cpp
        vonMises/Balloon.cpp
        vonMises/BilinearJ2.cpp
        vonMises/BilinearPeric.cpp
        vonMises/CustomGurson.cpp
        vonMises/CustomJ2.cpp
        vonMises/ExpGurson.cpp
        vonMises/ExpJ2.cpp
        vonMises/MultilinearJ2.cpp
        vonMises/NonlinearGurson.cpp
        vonMises/NonlinearJ2.cpp
        vonMises/NonlinearPeric.cpp
        vonMises/PolyJ2.cpp
        vonMises/Subloading.cpp
        vonMises/TableGurson.cpp
        vonMises/VAFCRP.cpp
        Wrapper/Rotation3D.cpp
        Wrapper/Stacked.cpp
        Wrapper/StressWrapper.cpp
        Wrapper/Substepping.cpp
)
