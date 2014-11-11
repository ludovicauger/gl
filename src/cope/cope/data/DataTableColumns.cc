/// @file   DataTableColumns.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataTableColumns.h"

#include "oda.h"
#include "Exceptions.h"

using namespace std;

DataTableColumns::DataTableColumns()
  : vector<DataColumn>()
{}

DataTableColumns::~DataTableColumns()
{}

size_t DataTableColumns::columnIndex(const string& name) const
{
    vector<size_t> indices;

    for (size_t i = 0; i < size(); i++)
        if (at(i).name() == name || at(i).name().find(name + "@") == 0)
                indices.push_back(i);

    if (indices.size() > 1)
        throw UserError(string("Ambiguous column name: '") + name + "'");

    if (indices.size() == 0)
        throw UserError(string("Column '") + name + "' not found.");

    return indices[0];
}

void DataTableColumns::addColumn(const string& name, const string& typeName)
{
    DataType type;

    if      (typeName == "INTEGER") type = INT;
    else if (typeName == "DOUBLE")  type = DOUBLE;
    else if (typeName == "STRING")  type = STRING;
    else
        throw UserError("Unsupported column type: " + typeName);

    push_back(DataColumn(name, type));
}

DataTableColumns& DataTableColumns::operator=(const odb::MetaData& metadata)
{
    clear();
    reserve(metadata.size());

    for (size_t i = 0; i < metadata.size(); i++)
    {
        odb::Column* c = metadata[i];
        DataType type;

        switch (c->type())
        {
            case odb::INTEGER:
                type = INT;
                break;
            case odb::REAL:
            case odb::DOUBLE:
                type = DOUBLE;
                break;
            case odb::STRING:
                type = STRING;
                break;
            case odb::BITFIELD:
                type = BITFIELD;
                break;
            default:
                ASSERT(!"Unexpected odb::ColumnType.");
        };

        push_back(DataColumn(c->name(), type));
    }

    return *this;
}
