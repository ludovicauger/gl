/// @file   BufrTypeTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/BufrTypeTable.h"
#include "cope/columns/BufrType.h"
#include "cope/utils/MakeVector.h"

namespace cope {

const std::vector<int> BufrTypeTable::codes_ = MakeVector<int>

    (BufrType::LAND_SURFACE)
    (BufrType::SEA_SURFACE)
    (BufrType::UPPER_AIR_SOUNDING)
    (BufrType::SATELLITE_SOUNDING)
    (BufrType::AIREP)
    (BufrType::SATOB)
    (BufrType::GROUND_BASED_RADAR)
    (BufrType::ERS_SSMI_SCAT)
    (BufrType::RADIANCE)
    (BufrType::SMOS)
    (BufrType::PAOB);

} // namespace cope
