/// @file   DataRow.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataRow.h"

template <>
std::string DataRow::get(int index) const
{
    const char *s = reinterpret_cast<const char*>(&data_[index]);

    size_t n = 0;
    for (; n < sizeof(double) && s[n]; ++n); 

    return std::string(s, n);
}

template <>
void DataRow::set(int index, const std::string& value)
{
    const char* v = value.c_str();
    char* d = reinterpret_cast<char*>(&data_[index]);

    size_t j = 0;
    for (; j < sizeof(double) && v[j]; ++j) d[j] = v[j];
    for (; j < sizeof(double); ++j) d[j] = ' ';
}
