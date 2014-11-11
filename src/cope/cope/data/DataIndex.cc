/// @file   DataIndex.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataIndex.h"

#include <cassert>
#include <numeric>
#include <functional>
#include <iterator>

#include "oda.h"

#include "cope/data/DataTable.h"

using namespace std;

DataIndex::DataIndex(DataTable& table, const string& columns)
  : table_(table),
    dims_(0),
    columns_(0),
    values_(0),
    select_(0),
    updated_(false)
{
    vector<string> names;
    Tokenizer(",")(columns, names);

    for (size_t i = 0; i < names.size(); ++i)
    {
        Column c;
        c.name = names[i];
        c.index = table.columns().columnIndex(c.name);
        columns_.push_back(c);
    }

    select_.resize(columns_.size());

    populate();
}

DataIndex::~DataIndex()
{}

void DataIndex::select(int index, double value)
{
    select_.at(index) = value;
    updated_ = false;
}

DataIndex::iterator DataIndex::begin()
{
    if (!updated_)
        update();
    return values_[position_].begin();
}

DataIndex::iterator DataIndex::end()
{
    assert(updated_);
    return values_[position_].end();
}

void DataIndex::update()
{
    Coords cs;
    ASSERT(coords(cs) == true && "DataIndex: No mach found!");
    position_ = position(cs);
    updated_ = true;
}

bool DataIndex::coords(Coords& coords) const
{
    assert(coords.size() == 0);

    for (size_t i = 0; i < columns_.size(); i++)
    {
        const vector<double>& values = columns_[i].sortedValues;
        vector<double>::const_iterator it;
        
        it = find(values.begin(), values.end(), select_[i]);

        if (it == values.end())
            return false;

        size_t d = (it - values.begin());
        coords.push_back(d);
    }

    return true;
}

size_t DataIndex::position(const Coords& coords) const
{
    size_t n = 1;
    size_t p = 0;

    assert(coords.size() == dims_.size());

    for (int i = coords.size() - 1; i >= 0; i--)
    {
        assert(coords[i] < dims_[i]);

        p += coords[i] * n;
        n *= dims_[i];
    }

    return p;
}

void DataIndex::populate()
{
    pass1();
    size_t size = accumulate(dims_.begin(), dims_.end(), 1, multiplies<unsigned long>());
    values_.resize(size);
    pass2();
}

void DataIndex::pass1()
{
    DataTable::iterator it = table_.begin();
    for (; it != table_.end(); ++it)
    {
        Columns::iterator c = columns_.begin();
        for (; c != columns_.end(); ++c)
            c->values.insert((*it)[c->index]);
    }

    for (size_t i = 0; i < columns_.size(); i++)
    {
        Column& c = columns_[i];
        copy(c.values.begin(), c.values.end(), back_inserter(c.sortedValues));
        sort(c.sortedValues.begin(), c.sortedValues.end());
        dims_.push_back(c.values.size());
    }
}

void DataIndex::pass2()
{
    size_t row = 0;
    for (DataTable::iterator it = table_.begin();
            it != table_.end(); ++it, ++row)
    {

        for (size_t i = 0; i < columns_.size(); i++)
        {
            const size_t index = columns_[i].index;
            select(index, (*it)[index]);
        }

        Coords c;
        ASSERT(coords(c) == true);
        size_t p = position(c);
        RowNumbers& rn = values_[p];
        rn.push_back(row);
    }
}
