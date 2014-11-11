/// @file   InitialValidator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/InitialValidator.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace { ReportFilterMaker<InitialValidator> factory("InitialValidator"); }

InitialValidator::InitialValidator(const odb::MetaData& metaData)
  : dateTimeValidator_(metaData),
    latLonValidator_(metaData)
{}

Report& InitialValidator::operator()(Report& report)
{
    latLonValidator_(report);
    dateTimeValidator_(report);

    return report;
}

} // namespace cope
