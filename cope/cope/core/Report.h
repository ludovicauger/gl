/// @file   Report.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_Report_H
#define cope_core_Report_H

#include <cstddef>
#include <vector>

#include "oda.h" // XXX: Including MetaData.h only is not sufficient.
#include "MetaData.h"

#include "cope/core/ReportIterator.h"
#include "cope/core/DataRow.h"

namespace cope {

/*! Represents observation report.
 *
 *  @ingroup core
 */
class Report
{
public:
    /// An iterator on Report rows.
    typedef ReportIterator iterator;

    /// Creates a new report object.
    Report(const odb::MetaData& metaData);

    /// Destroys report object.
    ~Report();

    /// Returns columns metadata.
    odb::MetaData& columns() { return metaData_; }

    /// Returns iterator to the first data row.
    iterator begin() { return ReportIterator(&data_[0], rowSize_, rowCount_); }

    /// Returns iterator past the last data row.
    iterator end() { return ReportIterator(); }

    /// Returns the number of rows.
    size_t size() { return rowCount_; }

    /// Changes the number of rows of the report.
    void resize(size_t rowCount)
    {
        data_.resize(rowCount * rowSize_);
        rowCount_ = rowCount;
    }

    /// Appends given data @p row to the report.
    void append(const DataRow& row)
    {
        data_.resize((rowCount_ + 1) * rowSize_);
        copy(row.begin(), row.end(), &data_[rowCount_ * rowSize_]);
        ++rowCount_;
    }

private:
    std::vector<double> data_;
    odb::MetaData metaData_;
    size_t rowSize_;
    unsigned int rowCount_;
};

} // namespace cope

#endif // cope_core_Report_H
