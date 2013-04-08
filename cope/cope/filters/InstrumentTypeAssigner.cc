/// @file   InstrumentTypeAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/InstrumentTypeAssigner.h"

#include "Log.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ObsType.h"
#include "cope/columns/CodeType.h"
#include "cope/columns/InstrumentType.h"

namespace cope {

namespace { ReportFilterMaker<InstrumentTypeAssigner> factory("InstrumentTypeAssigner"); }

InstrumentTypeAssigner::InstrumentTypeAssigner(const odb::MetaData& metaData)
  : entry_(metaData),
    table_(odb::MISSING_VALUE_INT)
{
    table_[CodeType::MANUAL_LAND_SYNOP] = InstrumentType::SYNOP;
    table_[CodeType::AUTOMATIC_LAND_SYNOP] = InstrumentType::SYNOP;
    table_[CodeType::SHIP_SYNOP] = InstrumentType::SYNOP;
    table_[CodeType::ABBREV_SHIP_SYNOP] = InstrumentType::SYNOP;
    table_[CodeType::REDUCED_SHIP_SYNOP] = InstrumentType::SYNOP;
    table_[CodeType::AUTOMATIC_SHIP_SYNOP] = InstrumentType::SYNOP;
    table_[CodeType::SYNOR] = InstrumentType::SYNOP;
    table_[CodeType::FRENCH_RADOME] = InstrumentType::SYNOP;
    table_[CodeType::METAR] = InstrumentType::SYNOP;
    table_[CodeType::CODAR] = InstrumentType::AIREP;
    table_[CodeType::AIREP] = InstrumentType::AIREP;
    table_[CodeType::SIMULATED_AIREP] = InstrumentType::AIREP;
    table_[CodeType::AMDAR] = InstrumentType::AIREP;
    table_[CodeType::ACARS] = InstrumentType::AIREP;
    table_[CodeType::COLBA] = InstrumentType::AIREP;
    table_[CodeType::SATEM] = 89;
}

Report& InstrumentTypeAssigner::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);
        assignInstrumentType(entry_);
    }

    return report;
}

void InstrumentTypeAssigner::assignInstrumentType(Entry& entry)
{
    entry.instrumentType() = table_[entry.codeType()];
}

} // namespace cope
