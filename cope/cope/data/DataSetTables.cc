/// @file   DataSetTables.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataSetTables.h"
#include "cope/data/DataTable.h"
#include "Exceptions.h"

using namespace std;

DataSetTables::DataSetTables(DataSet& owner)
  : owner_(owner),
    tableMap_(),
    tableSet_()
{}

void DataSetTables::insert(DataTable* table)
{
    ASSERT(!table->name().empty() && "DataTable with empty name not allowed.");
    ASSERT(!tableMap_.count(table->name()) && "Duplicate DataTable names not allowed.");
    ASSERT(!table->dataset() && "DataTable owned by other DataSet.");

    table->dataset(&owner_);
    tableMap_[table->name()] = table;
    tableSet_.insert(table);
}

DataSetTables::iterator DataSetTables::find(const string& name)
{
    DataTableSet::iterator it = tableSet_.begin();

    for (; it != tableSet_.end(); ++it)
    {
        if ((*it)->name() == name)
            return it;
    }

    return it;
}

DataTable* const DataSetTables::operator[](const string& name)
{
    DataTableMap::iterator it = tableMap_.find(name);

    if (it != tableMap_.end())
        return it->second;

    return 0;
}

const DataTable* const DataSetTables::operator[](const string& name) const
{
    return const_cast<const DataSetTables&>(*this)[name];
}

