/// @file   BiasCorrector.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/BiasCorrector.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/DatumEvent2.h"

namespace cope {

namespace { ReportFilterMaker<BiasCorrector> factory("BiasCorrector"); }

BiasCorrector::BiasCorrector(const odb::MetaData& metaData)
  : entry_(metaData)
{}

Report& BiasCorrector::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);
        applyBiasCorrection(entry_);
    }

    return report;
}

void BiasCorrector::applyBiasCorrection(Entry& entry)
{
    bool obsValueIsNotMissing = (entry.obsValue() != odb::MISSING_VALUE_REAL);
    bool biasCorrectionIsNotZero = (entry.biasCorrection() != 0.0);
    bool biasCorrectionIsNotMissing = (entry.biasCorrection() != odb::MISSING_VALUE_REAL);
    bool isNotCorrectedYet = !(entry.datumEvent2() & DatumEvent2::BIAS_CORRECTED_VALUE);

    if (obsValueIsNotMissing && biasCorrectionIsNotMissing &&
            biasCorrectionIsNotZero && isNotCorrectedYet)
    {
        entry.obsValue() -= entry.biasCorrection();
        entry.datumEvent2() |= DatumEvent2::BIAS_CORRECTED_VALUE;
    }
}

} // namespace cope
