/// @file   FinalObsErrorAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/FinalObsErrorAssigner.h"

#include <cmath>

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace {
    ReportFilterMaker<FinalObsErrorAssigner> factory("FinalObsErrorAssigner");
}

FinalObsErrorAssigner::FinalObsErrorAssigner(const odb::MetaData& metaData)
  : entry_(metaData)
{}

Report& FinalObsErrorAssigner::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);
        assignFinalObsError(entry_);
    }

    return report;
}

void FinalObsErrorAssigner::assignFinalObsError(Entry& entry)
{
    entry.finalError() = computeFinalObsError(entry.prescribedError(),
                         entry.persistenceError());
}

double FinalObsErrorAssigner::computeFinalObsError(double first, double second)
{
    bool firstIsNotMissing = (first != odb::MISSING_VALUE_REAL);
    bool secondIsNotMissing = (second != odb::MISSING_VALUE_REAL);

    return firstIsNotMissing ? secondIsNotMissing
        ? ::sqrt(first * first + second * second) : first
        : secondIsNotMissing ? second : odb::MISSING_VALUE_REAL;
}

} // namespace cope
