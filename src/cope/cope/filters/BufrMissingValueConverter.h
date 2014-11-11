/// @file   BufrMissingValueConverter.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_BufrMissingValueConverter_H
#define cope_filters_BufrMissingValueConverter_H

#include <vector>

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

/*! Converts BUFR missing values to ODB missing values.
 *
 *  @par Options:
 *  @li @p column_names list of columns to be processed (currently only one
 *  column can be specified)
 *
 *  @ingroup filters
 */
class BufrMissingValueConverter : public ReportFilter
{
public:
    explicit BufrMissingValueConverter(const odb::MetaData& metaData);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings);

private:
    void convert(double* data);

    const odb::MetaData metaData_;
    std::vector<size_t> columnIndexes_;
};

} // namespace cope

#endif // cope_filters_BufrMissingValueConverter_H
