/// @file   ObsTypeTable.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_table_ObsTypeTable_H
#define cope_table_ObsTypeTable_H

#include <map>
#include <vector>
#include <string>
#include <algorithm>

#include "cope/table/CodeTable.h"

namespace cope {

/// Describes codes of @c obstype column.

class ObsTypeTable : public CodeTable
{
public:
    /// An iterator over observation type codes.
    typedef std::vector<int>::const_iterator const_iterator;

    /// Returns iterator to the beginning of table.
    static const_iterator begin() { return codes_.begin(); }

    /// Returns iterator to the end of table.
    static const_iterator end() { return codes_.end(); }

    static int id(const std::string& n)
    {
        std::string name = n;
        transform(name.begin(), name.end(), name.begin(), ::toupper);
        std::map<std::string, int>::const_iterator it = names_.find(name);

        if (it == names_.end())
            return -1;
        
        return it->second;
    }

private:
    static const std::vector<int> codes_;
    static std::map<std::string, int> names_;
};

} // namespace cope

#endif // cope_table_ObsTypeTable_H
