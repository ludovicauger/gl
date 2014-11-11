/// @file   CodeTypeTable.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_table_CodeTypeTable_H
#define cope_table_CodeTypeTable_H

#include <vector>

#include "cope/table/CodeTable.h"

namespace cope {

/// Describes codes of @c codetype column.

class CodeTypeTable : public CodeTable
{
public:
    /// An iterator over code type codes.
    typedef std::vector<int>::const_iterator const_iterator;

    /// Returns iterator to the beginning of table.
    static const_iterator begin() { return codes_.begin(); }

    /// Returns iterator to the end of table.
    static const_iterator end() { return codes_.end(); }

private:
    static const std::vector<int> codes_;
};

} // namespace cope

#endif // cope_table_CodeTypeTable_H
