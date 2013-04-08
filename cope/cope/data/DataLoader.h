/// @file   DataLoader.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATALOADER_H_
#define DATALOADER_H_

#include <string>

class DataSet;
class DataTable;

/*! Loads data from a data source into a dataset.
 *  
 *  The DataLoader class is responsible for populating a DataSet with data
 *  from a data source. The DataLoader first inspects a schema of a data
 *  source and if necessary creates respective DataTable and DataLink
 *  objects. Then the loader fills all tables and links in a DataSet with
 *  data from the data source.
 *
 *  The following code snippet demonstrates how to use DataLoader to fill
 *  a DataSet with data from ODB file.
 *
 *  @code
 *  DataLoader loader("airep.odb");
 *  DataSet dataset("airep");
 *  loader.load(dataset);
 *  @endcode
 *
 *  @ingroup data
 */
class DataLoader
{
public:
    /// Creates a new loader given the @p path to the source.
    DataLoader(const std::string& path);

    /// Creates a new loader given the SQL @p query and the @p path to the source.
    DataLoader(const std::string& query, const std::string& path);

    /// Destroys DataLoader object.
    ~DataLoader();

    /// Populates @p dataset with data from the data source.
    void load(DataSet& dataset);

    /// Populates @p table with data from the data source.
    void load(DataTable& table) const;

private:
    DataLoader(const DataLoader&);
    DataLoader& operator=(const DataLoader&);

    void fillAll(DataTable& table) const;
    void fillQuery(DataTable& table) const;

    std::string query_;
    std::string path_;
};

#endif // DATALOADER_H_
