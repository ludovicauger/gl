/// @file   DataSetLinks.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataSetLinks.h"
#include "cope/data/DataLink.h"
#include "Exceptions.h"

DataSetLinks::DataSetLinks(DataSet& owner)
  : owner_(owner),
    linkSet_()
{}

void DataSetLinks::insert(DataLink* link)
{
    ASSERT(link != 0 && "Null DataLink pointers not allowed.");
    ASSERT(!linkSet_.count(link) && "Duplicate DataLinks not allowed.");
    ASSERT(!link->dataset() && "DataLink cannot be owned by other DataSet.");

    link->dataset(&owner_);
    linkSet_.insert(link);
}

DataSetLinks::iterator DataSetLinks::find(const DataTable* parent,
        const DataTable* child)
{
    for (iterator it = linkSet_.begin(), end = linkSet_.end();
            it != end; ++it)
    {
        DataLink& link = (**it);

        if (&link.parentTable() == parent && &link.childTable() == child)
            return it;
    }

    return linkSet_.end();
}
