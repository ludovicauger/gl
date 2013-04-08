/// @file   FinalChecker.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/FinalChecker.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/CodeType.h"

namespace cope {

namespace { ReportFilterMaker<FinalChecker> factory("FinalChecker"); }

FinalChecker::FinalChecker(const odb::MetaData& metaData)
  : entry_(metaData)
{}

Report& FinalChecker::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);
        doFinalCheck(entry_);
        setDepartures(entry_);
        resetDatumRdbFlag(entry_);
        initializeErrors(entry_);
    }

    return report;
}

void FinalChecker::doFinalCheck(Entry& entry)
{
    bool isObsValueMissing = (entry.obsValue() == odb::MISSING_VALUE_REAL);

    if (isObsValueMissing)
    {
        entry.datumStatus() |= DatumStatus::REJECTED;
    }
}

/// @todo Departures an_depar and fg_depar should be initialized to missing
/// value in bufr2odb layer.
void FinalChecker::setDepartures(Entry& entry)
{
    entry.analysisDeparture() = odb::MISSING_VALUE_REAL;
    entry.firstGuessDeparture() = odb::MISSING_VALUE_REAL;
}

void FinalChecker::resetDatumRdbFlag(Entry& entry)
{
    if (entry.codeType() == CodeType::AMV)
    {
        entry.datumRdbFlag().reset();
    }
}

/// @todo Observation errors should be properly initialized in bufr2odb layer.
void FinalChecker::initializeErrors(Entry& entry)
{
    if (entry.codeType() == CodeType::LEVEL_1C_RADIANCES)
    {
        entry.finalError() = odb::MISSING_VALUE_REAL;
        entry.prescribedError() = odb::MISSING_VALUE_REAL;
        entry.persistenceError() = odb::MISSING_VALUE_REAL;
        entry.firstGuessError() = odb::MISSING_VALUE_REAL;
    }
}

} // namespace cope
