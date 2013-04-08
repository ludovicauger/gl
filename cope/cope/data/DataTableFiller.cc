/// @file   DataTableFiller.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataTableFiller.h"

#include <cmath>

#include "cope/data/DataColumn.h"
#include "cope/data/DataTable.h"

using namespace std;

DataTableFiller::DataTableFiller(DataTable& table)
  : table_(table),
    columnIndexes_(0),
    linkLenIndexes_(0),
    rowBuffer_(0),
    rowBufferSize_(0)
{}

DataTableFiller::~DataTableFiller()
{
    if (rowBuffer_)
        delete [] rowBuffer_;
}

void DataTableFiller::addColumn(size_t sourceColumnIndex)
{
    columnIndexes_.push_back(sourceColumnIndex);
}

void DataTableFiller::addLink(size_t linkLenIndex)
{
    linkLenIndexes_.push_back(linkLenIndex);
}

DataTableFiller::iterator DataTableFiller::begin()
{
    if (!rowBuffer_ || columnIndexes_.size() > rowBufferSize_)
    {
        if (rowBuffer_)
            delete [] rowBuffer_;

        rowBufferSize_ = columnIndexes_.size();
        rowBuffer_ = new double [rowBufferSize_];
    }

    return DataTableFiller::iterator(*this);
}

DataTableFillerIterator::DataTableFillerIterator(DataTableFiller& owner)
  : owner_(&owner),
    table_(&owner.table_),
    columnIndexes_(owner.columnIndexes_),
    linkLenIndexes_(owner.linkLenIndexes_),
    rowBuffer_(owner.rowBuffer_),
    rowsToSkip_(0)
{}

DataTableFillerIterator::~DataTableFillerIterator()
{}

DataTableFillerIterator& DataTableFillerIterator::operator=(const double* data)
{
    if (!rowsToSkip_)
    {
        fillRow(data);
        updateRowsToSkip(data);
    }

    return *this;
}

DataTableFillerIterator& DataTableFillerIterator::operator++()
{
    rowsToSkip_ = rowsToSkip_ ? --rowsToSkip_ : 0u;
    return *this;
}

void DataTableFillerIterator::updateRowsToSkip(const double* data)
{
    // NOTE: This algorithm only accounts for one level deep table
    // hierarchies.
    rowsToSkip_ = 0;
    for (size_t i = 0; i < linkLenIndexes_.size(); i++)
        rowsToSkip_ = ::max(rowsToSkip_, (size_t)data[linkLenIndexes_[i]]);
}

void DataTableFillerIterator::fillRow(const double* data)
{
    for (size_t i = 0; i < columnIndexes_.size(); i++)
        rowBuffer_[i] = data[columnIndexes_[i]];
    table_->push_back(rowBuffer_);
}
