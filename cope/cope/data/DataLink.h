/// @file   DataLink.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATALINK_H_
#define DATALINK_H_

#include <iterator>
#include <vector>

#include "cope/data/DataTable.h"
#include "cope/data/DataTableRange.h"

class DataSet;
class DataSetLinks;
class DataLinkIterator;
class DataLinkFillerIterator;

/*! Represents a link between two DataTable objects.
 *
 *  @ingroup data
 */
class DataLink
{
    struct Entry
    {
        Entry(size_t offset, size_t length)
          : offset(offset),
            length(length)
        {}

        size_t offset;
        size_t length;
    };

    typedef std::vector<Entry> Entries;
public:
    /// Iterates trough DataLink entries.
    typedef DataLinkIterator iterator;

    /// Creates a new empty link objects.
    DataLink(DataTable& parent, DataTable& child);

    /// Creates and populates a new link object.
    DataLink(DataTable& parent, DataTable& child, const std::string&,
            const std::string&);

    /// Destroys link object.
    ~DataLink();

    /// Returns pointer to the dataset which the link is associated with.
    DataSet* dataset() { return owner_; }

    /// Returns reference to the parent table.
    DataTable& parentTable() { return parent_; }

    /// Returns const reference to the parent table.
    const DataTable& parentTable() const { return parent_; }

    /// Returns reference to the child table.
    DataTable& childTable() { return child_; }

    /// Returns const reference to the child table.
    const DataTable& childTable() const { return child_; }

    /// Returns iterator to the first link entry.
    iterator begin();

    /// Returns iterator past the last link entry.
    iterator end();

    /// Returns the number of link entries.
    size_t size() const { return entries_.size(); }

    /// Clears the link by removing all entries.
    /// @note Calling this method invalidates all exisisting iterators.
    void clear() { entries_.clear(); }

private:
    void dataset(DataSet* dataset) { owner_ = dataset; }
    void build(const std::string&, const std::string&);
    void push_back(const Entry entry) { entries_.push_back(entry); }

private:
    DataLink(const DataLink&);
    DataLink& operator=(const DataLink&);

    DataSet* owner_;
    DataTable& parent_;
    DataTable& child_;
    Entries entries_;

    friend class DataSetLinks;
    friend class DataLinkIterator;
    friend class DataLinkFillerIterator;
};

/*! Iterates on DataLink entries.
 *
 *  The DataLinkIterator represents a link between a single row of a parent
 *  table and a set of related rows from a child table. The respective child
 *  rows can be accessed through DataTableRange by dereferencing the iterator
 *  object.
 *
 *  An instance of DataLinkIterator can be obtained through @ref
 *  DataLink::begin "begin" and @ref DataLink::end "end" methods of the
 *  DataLink class.
 *
 *  @ingroup data
 */
class DataLinkIterator
  : public std::iterator<std::input_iterator_tag, const DataTableRange>
{
public:
    /// Dereferences the iterator.
    /// Returns reference to the DataTableRange providing access to
    /// the respective child table rows.
    const DataTableRange& operator*() const { return range_; }

    /// Dereferences the iterator.
    /// Returns pointer to the DataTableRange providing access to
    /// the respective child table rows.
    const DataTableRange* operator->() const { return &range_; }

    /// Pre-increments the iterator.
    /// Advances the iterator to the next DataTableRange of a child table.
    const DataLinkIterator& operator++();

    /// Compares two iterators for equality.
    /// Returns @c true if the iterator is equal to the @p other
    /// iterator, otherwise returns @c false.
    bool operator==(const DataLinkIterator& other) const
    { return (entry_ == other.entry_); }

    /// Compares two iterators for in-equality.
    /// Returns @c true if the iterator is not equal to the @p other
    /// iterator, otherwise returns @c false.
    bool operator!=(const DataLinkIterator& other) const
    { return (entry_ != other.entry_); }

private:
    DataLinkIterator(DataLink& owner, bool end);
    friend class DataLink;

private:
    DataLink* owner_;
    DataTable* child_;
    DataLink::Entries::const_iterator entry_;
    DataTableRange range_;
};

#endif // DATALINK_H_
