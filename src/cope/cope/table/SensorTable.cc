/// @file   SensorTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/SensorTable.h"
#include "cope/columns/Sensor.h"
#include "cope/utils/MakeVector.h"

namespace cope {

const std::vector<int> SensorTable::codes_ = MakeVector<int>

    (Sensor::HIRS)
    (Sensor::MSU)
    (Sensor::SSU)
    (Sensor::AMSUA)
    (Sensor::AMSUB)
    (Sensor::SSMI)
    (Sensor::VTPR1)
    (Sensor::VTPR2)
    (Sensor::TMI)
    (Sensor::SSMIS)
    (Sensor::IASI)
    (Sensor::AMSRE)
    (Sensor::MIRAS)
    (Sensor::ATMS)
    (Sensor::MVIRI)
    (Sensor::SEVIRI)
    (Sensor::IMAGER)
    (Sensor::MTSATIMG)
    (Sensor::WINDSAT)
    (Sensor::MWTS)
    (Sensor::MWHS)
    (Sensor::IRAS)
    (Sensor::MWRI)
    (Sensor::MOPITT)
    (Sensor::GPS)
    (Sensor::IGOR)
    (Sensor::SCATT)
    (Sensor::MIPAS)
    (Sensor::GOME)
    (Sensor::GOMOS)
    (Sensor::MERIS)
    (Sensor::SCIAMACHY)
    (Sensor::ASCAT)
    (Sensor::GRAS);

} // namespace cope
