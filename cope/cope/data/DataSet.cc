/// @file   DataSet.cc
/// @author Tomas Kral, ECMWF, 2012

#include <algorithm>
#include <functional>

#include "cope/data/DataSet.h"
#include "cope/data/DataTable.h"
#include "cope/data/DataLink.h"
#include "cope/data/DataSetTables.h"

using namespace std;

DataSet::DataSet(const string& name)
  : name_(name),
    tables_(*this),
    links_(*this)
{}

DataSet::~DataSet()
{
    for (DataSetTables::iterator it = tables_.begin();
            it != tables_.end(); ++it)
        delete (*it);
}

void DataSet::clear()
{
    for_each(tables_.begin(), tables_.end(), mem_fun(&DataTable::clear));
    for_each(links_.begin(), links_.end(), mem_fun(&DataLink::clear));
}
