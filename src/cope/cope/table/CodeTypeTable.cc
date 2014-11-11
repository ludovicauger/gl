/// @file   CodeTypeTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/CodeTypeTable.h"
#include "cope/columns/CodeType.h"
#include "cope/utils/MakeVector.h"

using namespace std;

namespace cope {

const vector<int> CodeTypeTable::codes_ = MakeVector<int>

    (CodeType::MANUAL_LAND_SYNOP)
    (CodeType::AUTOMATIC_LAND_SYNOP)
    (CodeType::SHIP_SYNOP)
    (CodeType::ABBREV_SHIP_SYNOP)
    (CodeType::REDUCED_SHIP_SYNOP)
    (CodeType::AUTOMATIC_SHIP_SYNOP)
    (CodeType::SYNOR)
    (CodeType::FRENCH_RADOME)
    (CodeType::METAR)
    (CodeType::GROUND_BASED_GPS)
    (CodeType::CODAR)
    (CodeType::AIREP)
    (CodeType::SIMULATED_AIREP)
    (CodeType::AMDAR)
    (CodeType::ACARS)
    (CodeType::COLBA)
    (CodeType::SATOB)
    (CodeType::HIGHRES_VIS_WIND)
    (CodeType::AMV)
    (CodeType::SST)
    (CodeType::BATHY)
    (CodeType::TESAC)
    (CodeType::ERS1_AS_DRIBU)
    (CodeType::DRIBU)
    (CodeType::LAND_TEMP)
    (CodeType::SHIP_TEMP)
    (CodeType::MOBILE_TEMP)
    (CodeType::ROCOB)
    (CodeType::SHIP_ROCOB)
    (CodeType::DROPSOND_TEMP)
    (CodeType::SIMULATED_TEMP)
    (CodeType::LAND_PILOT)
    (CodeType::SHIP_PILOT)
    (CodeType::AMERICAN_WIND_PROFILER)
    (CodeType::JAPANESE_WIND_PROFILER)
    (CodeType::EUROPEAN_WIND_PROFILER)
    (CodeType::DOPPLER_WIND_LIDAR)
    (CodeType::SATEM)
    (CodeType::HIGHRES_SIMULATED_TOVS)
    (CodeType::HIGHRES_SIMULATED_DWL)
    (CodeType::STOVS)
    (CodeType::GTSTB)
    (CodeType::GTS_BUFR_SATEM_250KM)
    (CodeType::GTST1)
    (CodeType::GTS_BUFR_SATEM_CLEAR_RADIANCE)
    (CodeType::GTST2)
    (CodeType::LEVEL_1C_RADIANCES)
    (CodeType::GTHR1)
    (CodeType::RTOVS)
    (CodeType::GTHR2)
    (CodeType::TOVS)
    (CodeType::SSMI)
    (CodeType::RETRIEVED_ATMOSPHERIC_CONSTITUENTS)
    (CodeType::SMOS)
    (CodeType::TCWC)
    (CodeType::PAOB)
    (CodeType::TYPHO)
    (CodeType::ERS1_SCAT)
    (CodeType::ERS2_SCAT)
    (CodeType::ASCAT)
    (CodeType::NSCAT)
    (CodeType::QUIKSCAT)
    (CodeType::OCEANSAT2_SCAT)
    (CodeType::GPS_RADIO_OCCULATION)
    (CodeType::LIMB_RADIANCES)
    (CodeType::RADAR)
    (CodeType::RADAR1)
    (CodeType::GROUND_BASED_RADAR)
    (CodeType::RADAR_RAIN_RATE);

} // namespace cope
