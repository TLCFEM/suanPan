#include "CatchHeader.h"

#include <Toolbox/shape.h>

namespace area = suanpan::geometry;

TEST_CASE("Shoelace Polygon Area", "[Utility][Utility.Shape]") {
    const mat C{{3, 4}, {5, 6}, {9, 5}, {12, 8}, {5, 11}};

    REQUIRE(Approx(30) == area::shoelace(C));
}
