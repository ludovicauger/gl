/// @file   GeoAreaTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/GeoAreaTable.h"
#include "cope/columns/GeoArea.h"
#include "cope/utils/MakeVector.h"

using namespace std;

namespace cope {

const vector<int> GeoAreaTable::codes_ = MakeVector<int>

    (GeoArea::GLOBAL)
    (GeoArea::NORTH_AMERICA_AND_EUROPE)
    (GeoArea::AFRICA_ARABIA_AND_SOUTH_AMERICA)
    (GeoArea::REST);

} // namespace cope
