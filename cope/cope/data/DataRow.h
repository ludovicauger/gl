/// @file   data/DataRow.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATAROW_H_
#define DATAROW_H_

#include <string>

/*! Represents a row of data in DataTable.
 *
 *  The DataRow class is used to retrieve or modify values in the given row of
 *  DataTable.
 *
 *  @code
 *  DataRow row = table[0]; // first row in the table
 *
 *  int time = row.get<int>(timeColumnIndex);
 *  double bias = row.get<double>(biasColumnIndex);
 *  string stationId = row.get<string>(stationIdColumnIndex);
 *
 *  row.set<int>(timeColumnIndex, 1130);
 *  row.set<double>(biasColumnIndex, 0.0);
 *  row.set<string>(stationIdColumnIndex, "ABCD");
 *  @endcode
 *
 *  @ingroup data
 */
class DataRow
{
public:
    DataRow(double* data) : data_(data) {}

    operator double*() { return data_; }
    operator const double*() const { return data_; }

    double& operator[](int index) { return data_[index]; }
    const double& operator[](int index) const { return data_[index]; }

    template <typename T>
    T get(int index) const { return static_cast<T>(data_[index]); }

    template <typename T>
    void set(int index, const T& value)
    { data_[index] = static_cast<double>(value); }

    double* data() { return data_; }
    const double* data() const { return data_; }

private:
    double* data_;
};

// Declaration of template specializations.
template <>
std::string DataRow::get<std::string>(int index) const;
template <>
void DataRow::set<std::string>(int index, const std::string& value);

#endif // DATAROW_H_
