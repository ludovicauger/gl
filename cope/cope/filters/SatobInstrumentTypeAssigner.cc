/// @file   SatobInstrumentTypeAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/SatobInstrumentTypeAssigner.h"

#include "Log.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ObsType.h"
#include "cope/columns/InstrumentType.h"

namespace cope {

namespace { ReportFilterMaker<SatobInstrumentTypeAssigner> factory("SatobInstrumentTypeAssigner"); }

SatobInstrumentTypeAssigner::SatobInstrumentTypeAssigner(const odb::MetaData& metaData)
  : entry_(metaData)
{}

Report& SatobInstrumentTypeAssigner::operator()(Report& report)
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

void SatobInstrumentTypeAssigner::assignInstrumentType(Entry& entry)
{
    if (entry.obsType() != ObsType::SATOB)
        return;

    if (entry.satelliteIdentifier() == odb::MISSING_VALUE_INT)
        return;

    if (entry.satelliteIdentifier() < SATOB_METEOSAT_LIMIT)
    
        entry.instrumentType() = InstrumentType::SATOB_METEOSAT;

    else if (entry.satelliteIdentifier() < SATOB_JAPAN_LIMIT)
    
        entry.instrumentType() = InstrumentType::SATOB_JAPAN;

    else if (entry.satelliteIdentifier() < SATOB_GEOS_LIMIT ||
             entry.satelliteIdentifier() == SATOB_TERRA ||
             entry.satelliteIdentifier() == SATOB_AQUA)

        entry.instrumentType() = InstrumentType::SATOB_GEOS;

    else if (entry.satelliteIdentifier() >= SATOB_INDIAN_LOWER_LIMIT &&
             entry.satelliteIdentifier() < SATOB_INDIAN_UPPER_LIMIT)

        entry.instrumentType() = InstrumentType::SATOB_INDIAN;

    else
    {
        entry.instrumentType() = odb::MISSING_VALUE_INT;
        Log::debug()
            << "SatobInstrumentTypeAssigner: Unknown satellite identifier ("
            << entry.satelliteIdentifier() << ", "
            << entry.obsType() << ", "
            << endl;
    }
}

} // namespace cope
