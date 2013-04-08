/// @file   GeoAreaTable.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_table_GeoAreaTable_H
#define cope_table_GeoAreaTable_H

#include <vector>

#include "cope/table/CodeTable.h"

namespace cope {

/// Describes codes of different geographical areas.
///
/// @note Codes provided by this class are not valid ODB codes. They are provided
/// just for convenience to allow having GeoAreaTableLookupTable which is necessary for
/// ErrorStatistics class.

class GeoAreaTable : public CodeTable
{
public:
    /// An iterator over geographical area codes.
    typedef std::vector<int>::const_iterator const_iterator;

    /// Returns iterator to the beginning of table.
    static const_iterator begin() { return codes_.begin(); }

    /// Returns iterator to the end of table.
    static const_iterator end() { return codes_.end(); }

private:
    static const std::vector<int> codes_;
};

} // namespace cope

#endif // cope_table_GeoAreaTable_H
