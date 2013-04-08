/// @file   RetrievalType.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_RetrievalType_H
#define cope_columns_RetrievalType_H

namespace cope {

/// Describes @c retrtype column.
/// @ingroup columns

class RetrievalType
{
public:
    enum Code {
        NO_AVERAGING_KERNEL = 0,
        AVERAGING_KERNEL = 1,
    };

    /// Returns the column name.
    static const char* columnName() { return "retrtype"; }
};

} // namespace cope

#endif // cope_columns_RetrievalType_H
