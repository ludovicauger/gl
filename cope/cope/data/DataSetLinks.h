/// @file   DataSetLinks.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATASETLINKS_H_
#define DATASETLINKS_H_

#include <set>

class DataLink;
class DataSet;
class DataTable;

/*! Represents a collection of dataset links.
 *
 *  The DataSetLinks collection can be accessed trough the @ref DataSet::links
 *  "links()" method of the DataSet class.
 *
 *  @ingroup data
 */
class DataSetLinks
{
    typedef std::set<DataLink*> DataLinkSet;
public:
    /// Iterates over links in dataset.
    typedef DataLinkSet::iterator iterator;

    /// Iterates over links in dataset (const version).
    typedef DataLinkSet::const_iterator const_iterator;

    /// Adds a link to the dataset.
    /// The DataSet takes ownership of the DataLink.
    void insert(DataLink* link);

    /// Finds a link between the @p parent and the @p child table.
    iterator find(const DataTable* const parent,
            const DataTable* const child);

    /// Returns the number of links in dataset.
    size_t size() const { return linkSet_.size(); }

    /// Returns true if there are no links in dataset.
    bool empty() const { return linkSet_.empty(); }

    /// Returns iterator to the first link in the collection.
    iterator begin() { return linkSet_.begin(); }

    /// Returns iterator past the last link in the collection.
    iterator end() { return linkSet_.end(); }

    /// Returns iterator to the first link in the collection (const overload).
    const_iterator begin() const { return linkSet_.begin(); }

    /// Returns iterator past the last link in the collection (const overload).
    const_iterator end() const { return linkSet_.end(); }

private:
    /// Creates a news collection of links.
    explicit DataSetLinks(DataSet& owner);

private:
    DataSetLinks(const DataSetLinks&);
    DataSetLinks& operator=(const DataSetLinks&);

    DataSet& owner_;
    DataLinkSet linkSet_;

    friend class DataSet;
};

#endif // DATASETLINKS_H_
