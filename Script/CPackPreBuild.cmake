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

if (CPACK_GENERATOR MATCHES "^(DEB|RPM)$")
    set(prefix "${CPACK_TEMPORARY_DIRECTORY}${CPACK_PACKAGING_INSTALL_PREFIX}")
    set(data "${prefix}/${CPACK_SP_DATADIR}")
    file(REMOVE
            "${prefix}/suanPan.sh"
            "${data}/suanPan.sublime-completions"
            "${data}/suanPan.sublime-syntax"
    )
    file(GLOB remaining "${data}/*")
    if (NOT remaining)
        file(REMOVE_RECURSE "${data}")
    endif ()
endif ()
