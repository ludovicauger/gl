/// @file   BufrMissingValueConverter.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/BufrMissingValueConverter.h"

#include <algorithm>
#include <functional>

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"

namespace {

bool isBufrMissingValue(double value)
{
    const double upperBound = 1.7e+38 + 1.e-10;
    const double lowerBound = 1.7e+38 - 1.e-10;
    return (value < lowerBound || value > upperBound) ? false : true;
}

} // namespace (anonymous)

namespace cope {

namespace {
    ReportFilterMaker<BufrMissingValueConverter>
    factory("BufrMissingValueConverter");
}

BufrMissingValueConverter::BufrMissingValueConverter(const odb::MetaData& metaData)
  : metaData_(metaData),
    columnIndexes_(0)
{}

void BufrMissingValueConverter::loadSettings(const Settings& settings)
{
#if defined(__xlC__)
    ASSERT(!"Class cope::Settings is not supported on IBM platform!");
#else
    std::string columnName = settings.get("column_names", "");

    if (columnName.length() > 0)
    {
        const size_t columnIndex = metaData_.columnIndex(columnName);
        columnIndexes_.push_back(columnIndex);
    }
#endif
}

Report& BufrMissingValueConverter::operator()(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        convert(*it);
    }

    return report;
}

void BufrMissingValueConverter::convert(double* data)
{
    for (std::vector<size_t>::iterator it = columnIndexes_.begin();
            it != columnIndexes_.end(); ++it)
    {
        const size_t index = *it;
        double& value = data[index];

        if (isBufrMissingValue(value))
        {
            value = odb::MISSING_VALUE_REAL;
        }
    }
}

} // namespace cope
