/// @file   DataIndex.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATA_INDEX_H_
#define DATA_INDEX_H_

#include <set>
#include <string>
#include <vector>

class DataTable;

class DataIndex
{
    struct Column
    {
        std::string name;
        size_t index;
        std::set<double> values;
        std::vector<double> sortedValues;
    };

    typedef std::vector<unsigned long> Dims;
    typedef std::vector<unsigned long> Coords;
    typedef std::vector<Column> Columns;
    typedef std::vector<size_t> RowNumbers;
    typedef std::vector<double> Select;
public:
    typedef std::vector<size_t>::iterator iterator;

    DataIndex(DataTable& table, const std::string& columns);
    ~DataIndex();

    DataTable& table() { return table_; }
    const DataTable& table() const { return table_; }

    void select(int columnIndex, double value);

    iterator begin();
    iterator end();

private:
    DataIndex(const DataIndex&);
    DataIndex& operator=(const DataIndex&);

    void populate();
    void pass1();
    void pass2();
    void update();
    bool coords(Coords& coords) const;
    size_t position(const Coords& coords) const;

    DataTable& table_;
    Dims dims_;
    Columns columns_;
    std::vector<RowNumbers> values_;
    Select select_;
    size_t position_;
    bool updated_;
};

#endif // DATA_INDEX_H_

#ifdef MAIN

int main(int argc, const char *argv[])
{
    DataTable table("radiosonde_bias_correction_table");
    odb::Select select(query);
    table.load(select);

    DataIndex index(table, "radiosonde_type,space_and_so_on")
    DataIndex& index = table.index("index_name");

    index.select(0, 3);
    index.select(1, 5.9);
    index.select(2, "Xf345");

    for (DataIndex::iterator it = index.begin();
            it != index.end() || table[*it][pressureColumn] != pressure; ++it)
    {
        double p = table[*it][pressureColumn];
    }
    return 0;
}

#endif // MAIN
