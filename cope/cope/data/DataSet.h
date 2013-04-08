/// @file   DataSet.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATASET_H_
#define DATASET_H_

#include <string>

#include "cope/data/DataSetTables.h"
#include "cope/data/DataSetLinks.h"

class DataTable;
class DataLink;

/*! Represents an in-memory cache of data.
 *
 *  The DataSet consists of a collection of DataTable objects that can be
 *  related to each other via DataLink objects. Whereas DataTable objects
 *  hold the actual data, DataLink objects allow you to navigate through
 *  the table hierarchy.
 *
 *  @ingroup data
 */
class DataSet
{
public:
    /// Creates a new dataset with the given name.
    explicit DataSet(const std::string& name);

    /// Destroys dataset object.
    ~DataSet();

    /// Returns reference to the collection of tables.
    DataSetTables& tables() { return tables_; }

    /// Returns reference to the collection of tables (const overload).
    const DataSetTables& tables() const { return tables_; }

    /// Returns reference to the collection of links.
    DataSetLinks& links() { return links_; }

    /// Returns reference to the collection of links (const overload).
    const DataSetLinks& links() const { return links_; }

    /// Clears the dataset by removing all rows in all tables.
    void clear();

private:
    DataSet(const DataSet&);
    DataSet& operator=(const DataSet&);

    std::string name_;
    DataSetTables tables_;
    DataSetLinks links_;
};

#endif // DATASET_H_
