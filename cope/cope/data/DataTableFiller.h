/// @file   DataTableFiller.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATATABLEFILLER_H_
#define DATATABLEFILLER_H_

#include <vector>
#include <iterator>

#include "cope/data/DataColumn.h" // DataType

class DataTable;
class DataTableFillerIterator;

/*! Fills DataTable with rows from data source.
 *
 *  The DataTableFiller class is responsible for filling up a DataTable with
 *  rows from data source (i.e. ODB file).
 *
 *  @ingroup data
 */
class DataTableFiller
{
public:
    typedef DataTableFillerIterator iterator;

    explicit DataTableFiller(DataTable& table);
    ~DataTableFiller();

    iterator begin();

    void addColumn(size_t sourceColumnIndex);
    void addLink(size_t linkLenIndex);

private:
    DataTableFiller(const DataTableFiller&);
    DataTableFiller& operator=(const DataTableFiller&);

    DataTable& table_;
    std::vector<size_t> columnIndexes_;
    std::vector<size_t> linkLenIndexes_;
    double* rowBuffer_;
    size_t rowBufferSize_;

    friend class DataTableFillerIterator;
};

class DataTableFillerIterator
  : public std::iterator<std::output_iterator_tag, DataTableFillerIterator>
{
public:
    explicit DataTableFillerIterator(DataTableFiller& owner);
    ~DataTableFillerIterator();

    DataTableFillerIterator& operator*() { return *this; }
    DataTableFillerIterator& operator=(const double* data);
    DataTableFillerIterator& operator++();

private:
    void updateRowsToSkip(const double* data);
    void fillRow(const double* data);

private:
    DataTableFiller* owner_;
    DataTable* table_;
    std::vector<size_t> columnIndexes_;
    std::vector<size_t> linkLenIndexes_;
    double* rowBuffer_;
    size_t rowsToSkip_;
};

#endif // DATATABLEFILLER_H_
