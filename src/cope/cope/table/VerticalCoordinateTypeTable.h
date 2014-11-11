/// @file   VerticalCoordinateTypeTable.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_table_VerticalCoordinateTypeTable_H
#define cope_table_VerticalCoordinateTypeTable_H

#include <vector>

#include "cope/table/CodeTable.h"

namespace cope {

/// Describes codes of @c vertco_type column.

class VerticalCoordinateTypeTable : public CodeTable
{
public:
    /// An iterator over vertical coordinate type codes.
    typedef std::vector<int>::const_iterator const_iterator;

    /// Returns iterator to the beginning of table.
    static const_iterator begin() { return codes_.begin(); }

    /// Returns iterator to the end of table.
    static const_iterator end() { return codes_.end(); }

private:
    static const std::vector<int> codes_;
};

} // namespace cope

#endif // cope_table_VerticalCoordinateTypeTable_H
