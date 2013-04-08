/// @file   DataTableColumns.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATATABLECOLUMNS_H_
#define DATATABLECOLUMNS_H_

#include <vector>
#include "cope/data/DataColumn.h"

namespace odb { class MetaData; }

/*! Represents a collection of table columns.
 *
 *  The DataTableColumns class defines a schema of a DataTable. You can access
 *  the DataTableColumns through the @ref DataTable::columns "columns()"
 *  method of a DataTable class.
 *
 *  @ingroup data
 */
class DataTableColumns : private std::vector<DataColumn>
{
    typedef std::vector<DataColumn> DataColumnVector;
public:
    // @fn void DataTableColumns::push_back(DataColumn column)
    // Appends the given @p column at the end of the collection.
    using DataColumnVector::push_back;

    // @fn size_t size() const
    // Returns the number of columns in the collection.
    using DataColumnVector::size;

    // @fn iterator DataTableColumns::begin()
    // Returns iterator pointing to the beginning of the collection.
    using DataColumnVector::begin;

    // @fn iterator DataTableColumns::end()
    // Returns iterator pointing past the end of the collection.
    using DataColumnVector::end;

    using DataColumnVector::operator[];
    using DataColumnVector::operator=;

    /// Iterates through columns in the collection.
    typedef DataColumnVector::iterator iterator;

    /// Iterates through columns in the collection (const version).
    typedef DataColumnVector::const_iterator const_iterator;

    /// Creates a new collection.
    DataTableColumns();

    /// Destroys the collection.
    ~DataTableColumns();

    /// Returns index of the column given its name.
    size_t columnIndex(const std::string& name) const;

    void addColumn(const std::string& name, const std::string& type);

    DataTableColumns& operator=(const odb::MetaData& metadata);
};

#endif // DATATABLECOLUMNS_H_
