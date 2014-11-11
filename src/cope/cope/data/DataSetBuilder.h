/// @file   DataSetBuilder.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATASETBUILDER_H_
#define DATASETBUILDER_H_

#include "oda.h"
// namespace odb { class MetaData; }
class DataSet;
class DataTable;
class DataLink;

/*! Builds a DataSet given the the source metadata.
 *
 *  The DataSetBuilder class is responsible for building a DataSet
 *  from the source metedata creating DataTable and DataLink objects.
 *
 *  @ingroup data
 */
class DataSetBuilder
{
public:
    /// Creates a new dataset builder.
    DataSetBuilder(const odb::MetaData& metadata);

    /// Builds dataset tables.
    void buildTables(DataSet& dataset) const;

    /// Builds dataset links.
    void buildLinks(DataSet& dataset) const;

private:
    static DataTable* createTable(DataSet& dataset, const std::string& name);

private:
    DataSetBuilder(const DataSetBuilder&);
    DataSetBuilder& operator=(const DataSetBuilder&);

    odb::MetaData metadata_;
};

#endif // DATASETBUILDER_H_
