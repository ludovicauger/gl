/// @file   CodeTable.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_table_CodeTable_H
#define cope_table_CodeTable_H

namespace cope {

/// A base class for all code tables.
///
/// Code tables are convenience static classes providing access to particular
/// ODB columns' codes.
///
/// @see FlagTable, LookupTable.

class CodeTable
{
protected:
    CodeTable();
    virtual ~CodeTable();
};

} // namespace cope

#endif // cope_table_CodeTable_H
