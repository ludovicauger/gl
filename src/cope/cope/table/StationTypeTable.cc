/// @file   StationTypeTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/StationTypeTable.h"
#include "cope/columns/StationType.h"
#include "cope/utils/MakeVector.h"

using namespace std;

namespace cope {

const vector<int> StationTypeTable::codes_ = MakeVector<int>

    (StationType::AUTOMATIC)
    (StationType::TODO);

} // namespace cope
