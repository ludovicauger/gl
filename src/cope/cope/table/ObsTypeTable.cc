/// @file   ObsTypeTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/ObsTypeTable.h"

#include <map>
#include <vector>

#include "cope/columns/ObsType.h"
#include "cope/utils/MakeVector.h"
#include "cope/utils/MakeMap.h"

using namespace std;

namespace cope {

const vector<int> ObsTypeTable::codes_ = MakeVector<int>

    (ObsType::SYNOP)
    (ObsType::AIREP)
    (ObsType::SATOB)
    (ObsType::DRIBU)
    (ObsType::TEMP)
    (ObsType::PILOT)
    (ObsType::SATEM)
    (ObsType::PAOB)
    (ObsType::SCATT)
    (ObsType::LIMB)
    (ObsType::RADAR)
    (ObsType::GBRADAR);

map<string, int> ObsTypeTable::names_ = MakeMap<string, int>

    ("SYNOP", ObsType::SYNOP)
    ("AIREP", ObsType::AIREP)
    ("SATOB", ObsType::SATOB)
    ("DRIBU", ObsType::DRIBU)
    ("TEMP", ObsType::TEMP)
    ("PILOT", ObsType::PILOT)
    ("SATEM", ObsType::SATEM)
    ("PAOB", ObsType::PAOB)
    ("SCATT", ObsType::SCATT)
    ("LIMB", ObsType::LIMB)
    ("RADAR", ObsType::RADAR)
    ("GBRADAR", ObsType::GBRADAR);

} // namespace cope
