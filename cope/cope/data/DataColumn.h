/// @file   DataColumn.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATACOLUMN_H_
#define DATACOLUMN_H_

#include <string>

enum DataType
{
    INT = 0,
    DOUBLE = 1,
    STRING = 2,
    BITFIELD = 4
};

/*! Represents a column in a DataTable.
 *
 *  @ingroup data
 */
class DataColumn
{
public:
    DataColumn(const std::string& name, DataType type);
    ~DataColumn();

    /// Gets name of the column.
    const std::string& name() const { return name_; }

    /// Gets type of the column.
    DataType type() const { return type_; }

private:
    std::string name_;
    DataType type_;
};

#endif // DATACOLUMN_H_
