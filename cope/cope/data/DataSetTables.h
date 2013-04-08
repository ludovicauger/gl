/// @file   DataSetTables.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATASETTABLES_H_
#define DATASETTABLES_H_

#include <map>
#include <set>
#include <string>

class DataSet;
class DataTable;

/*! Represets a collection of dataset tables.
 *
 *  The DataSetTables collection can be accessed trough the
 *  @ref DataSet::tables "tables()" method of the DataSet class.
 *
 *  To iterate through the collection of DataTable objects in a DataSet one
 *  can use DataSetTables::iterator class.
 *
 *  @code
 *  for (DataSetTables::iterator it = dataset.tables().begin();
 *          it != dataset.tables().end(); ++it)
 *  {
 *      DataTable* table = *it;
 *      cout << table->name() << endl;
 *  }
 *  @endcode
 *
 *  @ingroup data
 */
class DataSetTables
{
    typedef std::map<std::string, DataTable*> DataTableMap;
    typedef std::set<DataTable*> DataTableSet;
public:
    /// Iterates through the collection.
    typedef DataTableSet::iterator iterator;

    /// Adds a table to the collection.
    void insert(DataTable* table);

    /// Searches the collection for the table with given name.
    iterator find(const std::string& name);

    /// Returns pointer to table with the given name.
    DataTable* const operator[](const std::string& name);

    /// Returns pointer to table with the given name (const overload).
    const DataTable* const operator[](const std::string& name) const;

    /// Returns the number of tables in the collection.
    size_t size() const { return tableSet_.size(); }

    /// Returns true if there are no tables in the collection.
    bool empty() const { return tableSet_.empty(); }

    /// Returns iterator pointing to the beginning of the collection.
    iterator begin() { return tableSet_.begin(); }

    /// Returns iterator pointing past the end of the collection.
    iterator end() { return tableSet_.end(); }

private:
    /// Creates a new collection.
    explicit DataSetTables(DataSet& owner);

private:
    DataSetTables(const DataSetTables&);
    DataSetTables& operator=(const DataSetTables&);

    DataSet& owner_;
    DataTableMap tableMap_;
    DataTableSet tableSet_;

    friend class DataSet;
};

#endif // DATASETTABLES_H_
