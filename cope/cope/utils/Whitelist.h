/// @file   Whitelist.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_Whitelist_H
#define cope_utils_Whitelist_H

#include "cope/utils/Accessors.h"
#include "cope/utils/LookupTable.h"

namespace cope {

/// Whitelist lookup table.
/// @ingroup utils

class Whitelist : public VarNoLookupTable<CodeTypeLookupTable<bool> >
{
    typedef EntryMaker<CodeTypeAccessor, VarNoAccessor> Entry;
public:
    /// Creates a new whitelist object.
    Whitelist();

    /// Loads whitelist from file.
    void loadFromFile(const std::string& fileName);
};

} // namespace cope

#endif // cope_utils_Whitelist_H
