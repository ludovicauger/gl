/// @file   VerticalCoordinateTypeTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/VerticalCoordinateTypeTable.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/utils/MakeVector.h"

using namespace std;

namespace cope {

const vector<int> VerticalCoordinateTypeTable::codes_ = MakeVector<int>

    (VerticalCoordinateType::PRESSURE)
    (VerticalCoordinateType::GEOPOTENTIAL_HEIGHT)
    (VerticalCoordinateType::TOVS_CHANNEL)
    (VerticalCoordinateType::SCAT_CHANNEL)
    (VerticalCoordinateType::MODEL_LEVEL)
    (VerticalCoordinateType::IMPACT_PARAMETER)
    (VerticalCoordinateType::CHANNEL_NUMBER)
    (VerticalCoordinateType::CHANNEL_WAVELENGTH)
    (VerticalCoordinateType::CHANNEL_FREQUENCY);

} // namespace cope
