/// @file   DataSetBuilder.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataSetBuilder.h"

#include "oda.h"

#include "cope/data/DataSet.h"
#include "cope/data/DataTable.h"
#include "cope/data/DataLink.h"
#include "cope/data/DataColumn.h"

using namespace std;

namespace {

enum TokenType
{
    TABLE_COLUMN = 0,
    LINK_OFFSET_COLUMN = 1,
    LINK_LEN_COLUMN = 2
};

struct Token
{
    TokenType type;
    std::string columnName;
    odb::ColumnType columnType;
    std::string tableName;
    std::string parentTableName;
    std::string childTableName;
};

typedef std::vector<Token> TokenVector;

TokenVector tokenize(const odb::MetaData& metaData)
{
    TokenVector tokens;

    for (size_t i = 0; i < metaData.size(); i++)
    {
        size_t pos;
        Token token;
        odb::Column& column = *metaData[i];

        token.columnName = column.name();
        token.columnType = column.type();

        if ((pos = token.columnName.find(".offset@")) != string::npos)
        {
            token.type = LINK_OFFSET_COLUMN;
            token.childTableName = token.columnName.substr(0, pos);
            token.parentTableName = token.columnName.substr(pos + 8);
        }
        else if ((pos = token.columnName.find(".len@")) != string::npos)
        {
            token.type = LINK_LEN_COLUMN;
            token.childTableName = token.columnName.substr(0, pos);
            token.parentTableName = token.columnName.substr(pos + 5);
        }
        else
        {
            token.type = TABLE_COLUMN;
            pos = token.columnName.find("@");
            token.tableName = token.columnName.substr(pos + 1);

            if (token.tableName.empty())
                throw UserError("Column " + token.columnName
                       + "does not belong to any table.");
        }

        tokens.push_back(token);
    }

    return tokens;
}

DataType convertColumnType(odb::ColumnType type)
{
    switch (type)
    {
        case odb::INTEGER:  return INT;
        case odb::REAL:     return DOUBLE;
        case odb::DOUBLE:   return DOUBLE;
        case odb::STRING:   return STRING;
        case odb::BITFIELD: return BITFIELD;
        default: ASSERT(!"Unexpected odb::ColumnType.");
    };

    return DataType(0); // never reached
}

} // namespace

DataSetBuilder::DataSetBuilder(const odb::MetaData& metadata)
  : metadata_(metadata)
{}

void DataSetBuilder::buildTables(DataSet& dataset) const
{
    TokenVector tokens = tokenize(metadata_);

    for (size_t i = 0; i < tokens.size(); i++)
    {
        Token& token = tokens[i];
        odb::Column& column = *metadata_[i];

        if (token.type == TABLE_COLUMN)
        {
            DataTable* table = createTable(dataset, token.tableName);
            DataType type = convertColumnType(column.type());
            table->columns().push_back(DataColumn(token.columnName, type));
        }
    }
}

void DataSetBuilder::buildLinks(DataSet& dataset) const
{
    TokenVector tokens = tokenize(metadata_);

    Token previousToken;
    for (size_t i = 0; i < tokens.size(); i++)
    {
        Token& token = tokens[i];

        switch (token.type)
        {
        case (TABLE_COLUMN):
            break;
        case (LINK_OFFSET_COLUMN):
            // Nothing to be done here. We assume that offset columns
            // are always followed by len columns.
            break;

        case (LINK_LEN_COLUMN):
        {
            ASSERT(previousToken.type == LINK_OFFSET_COLUMN);
            ASSERT(previousToken.parentTableName == token.parentTableName);
            ASSERT(previousToken.childTableName == token.childTableName);

            // Create parent table if it does not already exist.
            DataTable* parent = createTable(dataset, token.parentTableName);

            // Create child table if it does not already exist.
            DataTable* child = createTable(dataset, token.childTableName);

            // Make sure the link does not already exist.
            ASSERT(dataset.links().find(parent, child) == dataset.links().end());

            DataLink* link = new DataLink(*parent, *child);
            dataset.links().insert(link);

        }   break;
        }

        previousToken = token;
    }
}

DataTable* DataSetBuilder::createTable(DataSet& dataset, const string& name)
{
    DataSetTables::iterator it = dataset.tables().find(name);

    if (it == dataset.tables().end())
    {
        DataTable* table = new DataTable(name);
        dataset.tables().insert(table);
        return table;
    }

    return (*it);
}
