/// @file   DataColumn.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataColumn.h"
#include "cope/data/DataTable.h"

using namespace std;

DataColumn::DataColumn(const string& name, DataType type)
  : name_(name),
    type_(type)
{}

DataColumn::~DataColumn()
{}
