/// @file   DataTable.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataTable.h"
#include "oda.h"

using namespace std;

DataTable::DataTable(const string& name)
  : owner_(0),
    name_(name),
    columns_(),
    buffer_(0)
{}

size_t DataTable::size() const
{
    ASSERT(buffer_.size() % columns_.size() == 0);
    return buffer_.size() / columns_.size();
}

DataRow DataTable::operator[](size_t rowNumber)
{
    return DataRow(&buffer_[rowNumber * columns_.size()]);
}

const DataRow DataTable::operator[](size_t rowNumber) const
{
    return const_cast<const DataTable&>(*this)[rowNumber];
}

void DataTable::reserve(size_t rowsNumber)
{
    buffer_.reserve(rowsNumber * columns_.size());
}

void DataTable::push_back(const double* data)
{
    const size_t nCols = columns_.size();
    for (size_t i = 0; i < nCols; ++i)
        buffer_.push_back(data[i]);
}

void DataTable::load(odb::Reader& reader)
{
    odb::Reader::iterator source = reader.begin();
    columns_ = source->columns();

    for (; source != reader.end(); ++source)
        push_back(source->data());
}

DataTable::iterator DataTable::begin()
{
    return DataTableIterator(*this, false);
}

DataTable::iterator DataTable::end()
{
    return DataTableIterator(*this, true);
}

DataTableIterator::DataTableIterator(DataTable& owner, bool end)
  : owner_(&owner),
    nCols_(owner.columns().size()),
    it_(end ? owner.buffer_.end() : owner.buffer_.begin())
{}

bool DataTableIterator::operator==(const DataTableIterator& other) const
{
    return (it_ == other.it_);
}

bool DataTableIterator::operator!=(const DataTableIterator& other) const
{
    return (it_ != other.it_);
}

DataTableIterator& DataTableIterator::operator++()
{
    it_ += nCols_;
    return *this;
}

DataTableIterator& DataTableIterator::operator+=(size_t distance)
{
    it_ += nCols_ * distance;
    return *this;
}

size_t DataTableIterator::operator-(const DataTableIterator& other) const
{
    return (it_ - other.it_) / nCols_;
}

DataTableIterator DataTableIterator::operator+(size_t distance) const
{
    DataTableIterator it(*this);
    it.it_ += distance * nCols_;
    return it;
}
