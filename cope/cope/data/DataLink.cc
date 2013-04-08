/// @file   DataLink.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataLink.h"

using namespace std;

DataLink::DataLink(DataTable& parent, DataTable& child)
  : owner_(0),
    parent_(parent),
    child_(child),
    entries_()
{}

DataLink::DataLink(DataTable& parent, DataTable& child,
        const string& parentColumn, const string& childColumn)
  : owner_(0),
    parent_(parent),
    child_(child),
    entries_()
{
    build(parentColumn, childColumn);
}

DataLink::~DataLink()
{}

DataLink::iterator DataLink::begin()
{
    return DataLink::iterator(*this, false);
}

DataLink::iterator DataLink::end()
{
    return DataLink::iterator(*this, true);
}

void DataLink::build(const string& parentColumn, const string& childColumn)
{
    entries_.reserve(parent_.size());

    size_t parentIndex = parent_.columns().columnIndex(parentColumn);
    size_t childIndex = child_.columns().columnIndex(childColumn);

    DataTable::iterator p = parent_.begin();
    DataTable::iterator c = child_.begin();

    for (size_t offset = 0, length = 0; p != parent_.end()
            && c != child_.end(); ++p)
    {
        double key = (*p)[parentIndex];

        for (length = 0; (*c)[childIndex] == key
                && c != child_.end(); ++c, ++length);

        entries_.push_back(Entry(offset, length));
        offset += length;
    }
}

DataLinkIterator::DataLinkIterator(DataLink& owner, bool end)
  : owner_(&owner),
    child_(&owner.child_),
    entry_(!end ? owner.entries_.begin() : owner.entries_.end()),
    range_(DataTableRange(child_->begin(), child_->begin() + entry_->length))
{}

const DataLinkIterator& DataLinkIterator::operator++()
{
    ++entry_;
    range_.advance(entry_->length);
    return *this;
}
