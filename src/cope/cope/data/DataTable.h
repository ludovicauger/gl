/// @file   DataTable.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATATABLE_H_
#define DATATABLE_H_

#include <string>
#include <vector>

#include "cope/data/DataRow.h"
#include "cope/data/DataColumn.h"
#include "cope/data/DataTableColumns.h"

namespace odb { class MetaData; class Reader; }

class DataSet;
class DataSetTables;
class DataTableIterator;

/*! Represents a memory-resident cache of data.
 *
 *  The purpose of the DataTable class is to provide an in-memory representation
 *  of database tables. In the present implementation, DataTabel can be loaded
 *  from odb file, or can be created programmatically.
 *
 *  @ingroup data
 */
class DataTable
{
public:
    /// Iterates over DataTable rows.
    typedef DataTableIterator iterator;

    /// Creates a new DataTable object.
    explicit DataTable(const std::string& name);

    /// Gets name of the table.
    const std::string& name() const { return name_; }

    /// Gets pointer to the dataset by which the table is owned.
    DataSet* dataset() { return owner_; }

    /// Gets reference to the collection of table columns.
    DataTableColumns& columns() { return columns_; }

    /// Gets reference to the collection of table columns (const overload).
    const DataTableColumns& columns() const { return columns_; }

    /// Sets DataTable columns.
    void columns(const DataTableColumns& columns) { columns_ = columns; }

    /// Sets DataTable columns.
    void columns(const odb::MetaData& metadata) { columns_ = metadata; }

    /// Returns true if the table is empty.
    bool empty() const { return buffer_.empty(); }

    /// Returns number of rows in the table.
    size_t size() const;

    /// Request to pre-allocate given number of rows.
    void reserve(size_t rowsNumber);

    /// Returns specific row of the table.
    DataRow operator[](size_t rowNumber);

    /// Returns specific row of the table (const overload).
    const DataRow operator[](size_t rowNumber) const;

    /// Appends row at the end of table.
    /// This method is provided for compatibility with STL algorithms.
    void push_back(const double* data);

    /// Loads DataTable from odb file.
    /// This method will first initialize schema of DataTable object and populate
    /// the table with all rows found in the odb file.
    void load(odb::Reader& reader);

    /// Returns iterator to the beginning of table.
    iterator begin();

    /// Returns iterator to the end of table.
    iterator end();

    /// Clears the table by removing all rows.
    void clear() { buffer_.clear(); }

private:
    /// Sets the ownership by the given dataset.
    void dataset(DataSet* dataset) { owner_ = dataset; }

private:
    DataTable(const DataTable&);
    DataTable& operator=(const DataTable&);

    DataSet* owner_;
    std::string name_;
    DataTableColumns columns_;
    std::vector<double> buffer_;

    friend class DataTableIterator;
    friend class DataSetTables;
};

/*! Iterates over DataTable rows.
 *
 *  @ingroup data
 */
class DataTableIterator
  : public std::iterator<std::random_access_iterator_tag, DataRow>
{
public:
    DataRow operator*() { return DataRow(&(*it_)); }
    bool operator==(const DataTableIterator& other) const;
    bool operator!=(const DataTableIterator& other) const;
    DataTableIterator& operator++();
    DataTableIterator& operator+=(size_t distance);
    size_t operator-(const DataTableIterator& other) const;
    DataTableIterator operator+(size_t distance) const;

private:
    DataTableIterator(DataTable& owner, bool end);
    friend class DataTable;

private:
    DataTable* owner_;
    size_t nCols_;
    std::vector<double>::iterator it_;
};

#endif // DATATABLE_H_
