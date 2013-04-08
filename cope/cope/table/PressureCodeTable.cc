/// @file   PressureCodeTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/PressureCodeTable.h"
#include "cope/columns/PressureCode.h"
#include "cope/utils/MakeVector.h"

namespace cope {

const std::vector<int> PressureCodeTable::codes_ = MakeVector<int>

    (PressureCode::SEA_LEVEL_PRESSURE)
    (PressureCode::STATION_LEVEL_PRESSURE)
    (PressureCode::GEOPOTENTIAL_AT_850HPA)
    (PressureCode::GEOPOTENTIAL_AT_700HPA)
    (PressureCode::PRESSURE_AT_500GPM)
    (PressureCode::PRESSURE_AT_1000GPM)
    (PressureCode::PRESSURE_AT_2000GPM)
    (PressureCode::PRESSURE_AT_3000GPM)
    (PressureCode::PRESSURE_AT_4000GPM)
    (PressureCode::GEOPOTENTIAL_AT_900HPA)
    (PressureCode::GEOPOTENTIAL_AT_1000HPA)
    (PressureCode::GEOPOTENTIAL_AT_500HPA)
    (PressureCode::GEOPOTENTIAL_AT_925HPA);

} // namespace cope
