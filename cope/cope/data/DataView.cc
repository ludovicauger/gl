/// @file   DataView.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataView.h"
#include "cope/data/DataSet.h"
#include "cope/data/DataTableRange.h"
#include "Exceptions.h"

using namespace std;

DataViewFiller::DataViewFiller(DataView& view, DataLink& link)
  : view_(&view),
    fillLinks_(view.viewLinks_),
    linkIt_(link.begin()),
    linkEnd_(link.end()),
    parentIt_(link.parentTable().begin()),
    childIt_((*linkIt_).begin()),
    childEnd_((*linkIt_).end()),
    parentOffset_(0),
    parentSize_(link.parentTable().columns().size()),
    childOffset_(0),
    childSize_(link.childTable().columns().size()),
    linkOffset_(0),
    linkSize_(2),
    offset_(0),
    fillParent_(true)
{
    ASSERT(link.size() == link.parentTable().size());

    parentOffset_ = columnIndex(link.parentTable().columns()[0].name());
    childOffset_ = columnIndex(link.childTable().columns()[0].name());

    if (fillLinks_)
    {
        string parentName = link.parentTable().name();
        string childName = link.childTable().name();
        linkOffset_ = columnIndex(childName + ".offset@" + parentName);
    }
}

void DataViewFiller::fill(double* data)
{
    if (fillParent_)
    {
        copy((*parentIt_).data(), (*parentIt_).data() + parentSize_,
                data + parentOffset_);

        if (fillLinks_)
        {
            const DataTableRange& range = *linkIt_;

            data[linkOffset_] = offset_;
            data[linkOffset_ + 1] = range.size();

            offset_ += range.size();
        }

        ++parentIt_;
        ++linkIt_;

        fillParent_ = false;
    }

    copy((*childIt_).data(), (*childIt_).data() + childSize_,
            data + childOffset_);
    ++childIt_;

    if ((childIt_ == childEnd_) && (linkIt_ != linkEnd_))
    {
        childIt_ = (*linkIt_).begin();
        childEnd_ = (*linkIt_).end();
        fillParent_ = true;
    }
}

bool DataViewFiller::done() const
{
    return (linkIt_ == linkEnd_) && (childIt_ == childEnd_);
}

size_t DataViewFiller::columnIndex(const string& name) const
{
    vector<size_t> indices;

    for (size_t i = 0; i < view_->columns().size(); i++)
        if (view_->columns().at(i).name() == name
                || view_->columns().at(i).name().find(name + "@") == 0)
            indices.push_back(i);

    if (indices.size() > 1)
        throw UserError(string("Ambiguous column name: '") + name + "'");

    if (indices.size() == 0)
        throw UserError(string("Column '") + name + "' not found.");

    return indices[0];
}

DataView::DataView(DataSet& dataset, bool viewLinks)
  : dataset_(dataset),
    columns_(),
    fillers_(),
    rowBuffer_(0),
    rowBufferSize_(0),
    viewLinks_(viewLinks)
{
    for (DataSetLinks::const_iterator it = dataset.links().begin();
            it != dataset.links().end(); ++it)
    {
        const DataLink& link = **it;

        rowBufferSize_ += link.parentTable().columns().size();
        rowBufferSize_ += link.childTable().columns().size();

        if (viewLinks_)
            rowBufferSize_ += 2; // offset and length column
    }

    rowBuffer_ = new double [rowBufferSize_];

    for (DataSetLinks::const_iterator it = dataset.links().begin();
            it != dataset.links().end(); ++it)
    {
        const DataLink& link = **it;
        const DataTable& parent = link.parentTable();

        columns_.insert(columns_.end(), parent.columns().begin(),
                parent.columns().end());
    }

    if (viewLinks_)
    {
        for (DataSetLinks::const_iterator it = dataset.links().begin();
                it != dataset.links().end(); ++it)
        {
        const DataLink& link = **it;
        const DataTable& parent = link.parentTable();
        const DataTable& child = link.childTable();

            columns_.push_back(DataColumn(child.name() + ".offset@"
                        + parent.name(), INT));    
            columns_.push_back(DataColumn(child.name() + ".len@"
                        + parent.name(), INT));    
        }
    }

    for (DataSetLinks::const_iterator it = dataset.links().begin();
            it != dataset.links().end(); ++it)
    {
        const DataLink& link = **it;
        const DataTable& child = link.childTable();

        columns_.insert(columns_.end(), child.columns().begin(),
                child.columns().end());
    }

    for (DataSetLinks::iterator it = dataset.links().begin();
            it != dataset.links().end(); ++it)
    {
        DataLink& link = **it;
        DataViewFiller filler(*this, link);
        fillers_.push_back(filler);
    }
}

DataView::~DataView()
{
    if (rowBuffer_)
        delete [] rowBuffer_;
}

DataView::iterator DataView::begin()
{
    return DataView::iterator(*this, false);
}

DataView::iterator DataView::end()
{
    return DataView::iterator(*this, true);
}

DataViewIterator::DataViewIterator(DataView& owner, bool end)
  : owner_(&owner),
    fillers_(end ? 0 : &owner.fillers_),
    rowBuffer_(end ? 0 : owner.rowBuffer_),
    rowBufferSize_(end ? 0 : owner.rowBufferSize_),
    done_(end ? true : false)
{
    if (!done_)
    {
        for (DataViewFillers::iterator it = fillers_->begin(),
                end = fillers_->end(); it != end; ++it)
        {
            DataViewFiller& filler = *it;
            filler.fill(rowBuffer_);
        }
    }
}

bool DataViewIterator::operator!=(const DataViewIterator& other)
{
    ASSERT(owner_ == other.owner_);

    if (done_)
        return false;
    else
        done_ = (*fillers_)[0].done();
    return true;
}

DataViewIterator& DataViewIterator::operator++()
{
    if (!done_)
    {
        for (DataViewFillers::iterator it = fillers_->begin(),
                end = fillers_->end(); it != end; ++it)
        {
            DataViewFiller& filler = *it;
            filler.fill(rowBuffer_);
        }
    }

    return *this;
}
