/// @file   DataLoader.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataLoader.h"

#include <cassert>

#include "oda.h"
#include "MetaDataReader.h"
#include "MetaDataReaderIterator.h"

#include "cope/data/DataSet.h"
#include "cope/data/DataSetBuilder.h"
#include "cope/data/DataSetFiller.h"
#include "cope/data/DataTable.h"

using namespace std;

DataLoader::DataLoader(const string& path)
  : query_(""),
    path_(path)
{}

DataLoader::DataLoader(const string& query, const string& path)
  : query_(query),
    path_(path)
{}

DataLoader::~DataLoader()
{}

void DataLoader::load(DataSet& dataset)
{
    assert(dataset.tables().empty());
    assert(dataset.links().empty());

    odb::Reader reader(path_);
    odb::Reader::iterator source = reader.begin();
    odb::MetaData& metadata = source->columns();

    // Since SQL queries may invalidate links' offset/length columns, data
    // links can be built only from non-query data sources.
    DataSetBuilder builder(metadata);
    builder.buildTables(dataset);
    if (query_.empty())
        builder.buildLinks(dataset);

    DataSetFiller filler(dataset, metadata);
    DataSetFiller::iterator target = filler.begin();

    for (; source != reader.end(); ++source, ++target)
        *target = source->data();
}

void DataLoader::load(DataTable& table) const
{
    if (query_.empty())
        fillAll(table);
    else
        fillQuery(table);
}

void DataLoader::fillAll(DataTable& table) const
{
    typedef odb::MetaDataReader<odb::MetaDataReaderIterator> OdbMetaDataReader;

    assert(table.empty());

    OdbMetaDataReader meta(path_);
    OdbMetaDataReader::iterator it = meta.begin();

    size_t rowsNumber;
    for (; it != meta.end(); ++it)
        rowsNumber += it->columns().rowsNumber();

    table.reserve(rowsNumber);

    odb::Reader reader(path_);
    odb::Reader::iterator source = reader.begin();

    table.columns(source->columns());

    for (; source != reader.end(); ++source)
        table.push_back(source->data());
}

void DataLoader::fillQuery(DataTable& table) const
{
    assert(table.empty());

    odb::Select select(query_);
    odb::Select::iterator source = select.begin();

    table.columns(source->columns());

    for (; source != select.end(); ++source)
        table.push_back(source->data());
}
