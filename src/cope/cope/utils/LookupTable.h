/// @file   LookupTable.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_LookupTable_H
#define cope_utils_LookupTable_H

#include <vector>
#include <algorithm>
#include <cassert>
#include <limits>
#include <iterator>

#include "cope/table/ObsGroupTable.h"
#include "cope/table/ObsTypeTable.h"
#include "cope/table/CodeTypeTable.h"
#include "cope/table/VarNoTable.h"
#include "cope/table/GeoAreaTable.h"

namespace cope {

template <typename T> class LookupTableIterator;

/*! Provides fast table lookups based on numerical keys.
 * 
 *  @tparam T Data type of lookup table elements.
 * 
 *  @ingroup utils
 */
template <typename T>
class LookupTable
{
public:
    /// Type definition for @c T& reference.
    typedef typename std::vector<T>::reference reference;

    /// Type definition for @c const @c T& reference.
    typedef typename std::vector<T>::const_reference const_reference;

    /// Type used for lookup table keys.
    typedef long key_type;

    /// The LookupTable iterator.
    typedef LookupTableIterator<T> iterator;

    /// Creates an empty lookup table.
    LookupTable();

    /// Creates a lookup table for the given set of keys.
    ///
    /// @param firstKey     position of the first key in the sequence
    /// @param lastKey      position past the last key in the sequence
    /// @param defaultValue default value used to initialize lookup table elements
    ///
    /// @tparam KeyIterator input iterator on the sequence of keys
    /// @tparam T           data type of lookup table elements

    template <typename KeyIterator>
    LookupTable(KeyIterator firstKey, KeyIterator lastKey, const T& defaultValue = T());

    /// Creates a lookup table from the given set of keys and values.
    ///
    /// @param firstKey    position of the first key in the sequence
    /// @param lastKey     position of the last key in the sequence
    /// @param firstValue  position of the first value in the sequence
    ///
    /// @tparam KeyIterator    Input iterator on the sequence of keys.
    /// @tparam ValueIterator Input iterator on the sequence of values.

    template <typename KeyIterator, typename ValueIterator>
    LookupTable(KeyIterator firstKey, KeyIterator lastKey, ValueIterator firstValue);

    /// Default destructor.
    ~LookupTable() {};

    /// Returns number of elements in the lookup table.
    size_t size() { return values_.size(); }

    /// Returns value referred by the given @c key.
    /// @param key lookup key

    reference operator[](key_type key)
    {
        long mi = key + offset_;
        assert("Invalid key!" && mi >= 0 && mi < (long)mapping_.size());
        const size_t& index = mapping_[mi];
        assert("Invalid key!" && index != MISSING);
        return values_[index];
    }

    /// Returns value referred by the given @c key.
    /// @param key lookup key

    const_reference operator[](key_type key) const
    {
        long mi = key + offset_;
        assert("Invalid key!" && mi >= 0 && mi < (long)mapping_.size());
        const size_t& index = mapping_[mi];
        assert("Invalid key!" && index != MISSING);
        return values_[index];
    }

    /// Assigns values from @p other lookup table.
    LookupTable<T>& operator=(const LookupTable<T>& other);

    /// Returns iterator to the beginning of the lookup table.
    iterator begin() { return iterator(this, values_.begin(), values_.end()); }

    /// Returns iterator to the end of lookup table.
    iterator end() { return iterator(0); }

private:
    static const size_t MISSING;

    template <typename KeyIterator>
    void initMapping(KeyIterator firstKey, KeyIterator lastKey);

    std::vector<size_t> mapping_;
    long offset_;
    std::vector<key_type> keys_;
    std::vector<T> values_;
};

template <typename T>
const size_t LookupTable<T>::MISSING = std::numeric_limits<size_t>::max();

template <typename T>
LookupTable<T>::LookupTable() : mapping_(0), offset_(0), keys_(0), values_(0) {}

template <typename T>
template <typename KeyIterator>
LookupTable<T>::LookupTable(KeyIterator firstKey, KeyIterator lastKey, const T& defaultValue)
  : mapping_(0),
    offset_(0),
    keys_(firstKey, lastKey),
    values_(lastKey - firstKey, defaultValue)
{
    initMapping(firstKey, lastKey);
}

template <typename T>
template <typename KeyIterator, typename ValueIterator>
LookupTable<T>::LookupTable(KeyIterator firstKey, KeyIterator lastKey, ValueIterator firstValue)
  : mapping_(0),
    offset_(0),
    keys_(firstKey, lastKey),
    values_(firstValue, firstValue + std::distance(firstKey, lastKey))
{
    initMapping(firstKey, lastKey);
}

template <typename T>
template <typename KeyIterator>
void LookupTable<T>::initMapping(KeyIterator firstKey, KeyIterator lastKey)
{
    key_type max = *std::max_element(firstKey, lastKey); 
    key_type min = *std::min_element(firstKey, lastKey); 
    size_t extent = max - min + 1;
    offset_ = -min;
    mapping_.resize(extent, MISSING);
    for (KeyIterator it = firstKey; it != lastKey; ++it)
        mapping_[*it + offset_] = it - firstKey;
}

template <typename T>
LookupTable<T>& LookupTable<T>::operator=(const LookupTable<T>& other)
{
    LookupTable& self = *this;

    if (&self == &other)
        return self;

    self.mapping_ = other.mapping_;
    self.offset_ = other.offset_;
    self.keys_ = other.keys_;
    self.values_ = other.values_;

    return self;
}

/// Lookup table indexed by GeoArea codes.
/// @tparam T Data type of lookup table elements.

template <typename T>
class GeoAreaLookupTable : public LookupTable<T>
{
public:
    /// Creates GeoArea lookup table.
    /// @param value Default value used to initialize lookup table elements.
    /// @tparam T    Data type of lookup table elements.

    GeoAreaLookupTable(const T& value = T())
        : LookupTable<T>(GeoAreaTable::begin(), GeoAreaTable::end(), value) {}
};

/// Lookup table indexed by ObsGroup codes.
/// @tparam T Data type of lookup table elements.

template <typename T>
class ObsGroupLookupTable : public LookupTable<T>
{
public:
    /// Creates ObsGroup lookup table.
    /// @param value Default value used to initialize lookup table elements.
    /// @tparam T    Data type of lookup table elements.

    ObsGroupLookupTable(const T& value = T())
        : LookupTable<T>(ObsGroupTable::begin(), ObsGroupTable::end(), value) {}
};

/// Lookup table indexed by ObsType codes.
/// @tparam T Data type of lookup table elements.

template <typename T>
class ObsTypeLookupTable : public LookupTable<T>
{
public:
    /// Creates ObsType lookup table.
    /// @param value Default value used to initialize lookup table elements.
    /// @tparam T    Data type of lookup table elements.

    ObsTypeLookupTable(const T& value = T())
        : LookupTable<T>(ObsTypeTable::begin(), ObsTypeTable::end(), value) {}
};

/// Lookup table indexed by CodeType codes.
/// @tparam T Data type of lookup table elements.

template <typename T>
class CodeTypeLookupTable : public LookupTable<T>
{
public:
    /// Creates CodeType lookup table.
    /// @param value Default value used to initialize lookup table elements.
    /// @tparam T    Data type of lookup table elements.

    CodeTypeLookupTable(const T& value = T())
        : LookupTable<T>(CodeTypeTable::begin(), CodeTypeTable::end(), value) {}
};

/// Lookup table indexed by VarNo codes.
/// @tparam T Data type of lookup table elements.

template <typename T>
class VarNoLookupTable : public LookupTable<T>
{
public:
    /// Creates VarNo lookup table.
    /// @param value Default value used to initialize lookup table elements.
    /// @tparam T    Data type of lookup table elements.

    VarNoLookupTable(const T& value = T())
        : LookupTable<T>(VarNoTable::begin(), VarNoTable::end(), value) {}
};

} // namespace cope

#endif // cope_utils_LookupTable_H
