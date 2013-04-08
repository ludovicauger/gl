/// @file   InstrumentTypeTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/InstrumentTypeTable.h"
#include "cope/columns/InstrumentType.h"
#include "cope/utils/MakeVector.h"

using namespace std;

namespace cope {

const vector<int> InstrumentTypeTable::codes_ = MakeVector<int>

    (InstrumentType::SYNOP)
    (InstrumentType::AIREP)
    (InstrumentType::SATOB_GEOS)
    (InstrumentType::SATOB_METEOSAT)
    (InstrumentType::SATOB_INDIAN)
    (InstrumentType::SATOB_JAPAN);

} // namespace cope
