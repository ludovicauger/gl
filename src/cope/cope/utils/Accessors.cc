/// @file   Accessors.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/utils/Accessors.h"

namespace cope {

template <typename DerivedAccessor>
ColumnAccessor<DerivedAccessor>::ColumnAccessor(unsigned int columnIndex, const char* columnName)
  : pointer_(0),
    index_(columnIndex),
    name_(columnName)
{}

template <typename DerivedAccessor>
ColumnAccessor<DerivedAccessor>::~ColumnAccessor()
{}

ValueAccessor::ValueAccessor(unsigned int columnIndex, const char* columnName)
  : ColumnAccessor<ValueAccessor>(columnIndex, columnName)
{}

ValueAccessor::~ValueAccessor()
{}

std::ostream& operator<<(std::ostream& stream, const ValueAccessor& accessor)
{
    return stream << accessor.name_ << "=" << static_cast<double>(accessor);
} 

StringAccessor::StringAccessor(unsigned int columnIndex, const char* columnName)
  : ColumnAccessor<StringAccessor>(columnIndex, columnName)
{}

StringAccessor::~StringAccessor()
{}

std::ostream& operator<<(std::ostream& stream, const StringAccessor& accessor)
{
    return stream << accessor.name_ << "=" << static_cast<const char*>(accessor);
} 

CodeAccessor::CodeAccessor(unsigned int columnIndex, const char* columnName)
  : ColumnAccessor<CodeAccessor>(columnIndex, columnName)
{}

CodeAccessor::~CodeAccessor()
{}

std::ostream& operator<<(std::ostream& stream, const CodeAccessor& accessor)
{
    return stream << accessor.name_ << "=" << static_cast<int>(accessor);
} 

std::ostream& operator<<(std::ostream& stream, const BitfieldAccessor& accessor)
{
    return stream << accessor.name_ << "=" << static_cast<int>(accessor);
} 

BitfieldAccessor::BitfieldAccessor(unsigned int columnIndex, const char* columnName)
  : ColumnAccessor<BitfieldAccessor>(columnIndex, columnName)
{}

BitfieldAccessor::~BitfieldAccessor()
{}

} // namespace cope
