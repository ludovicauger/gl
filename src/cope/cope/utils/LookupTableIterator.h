/// @file   LookupTableIterator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_LookupTableIterator_H
#define cope_utils_LookupTableIterator_H

#include <vector>

namespace cope {

template <typename T> class LookupTable;

/// An iterator over LookupTable elements.
/// @tparam T Data type of lookup table elements.
/// @ingroup utils

template <typename T>
class LookupTableIterator
{
public:
    LookupTableIterator(const LookupTable<T>* table, typename std::vector<T>::iterator it,
            typename std::vector<T>::iterator end);

    LookupTableIterator(const LookupTable<T>* table);

    LookupTableIterator(const LookupTableIterator<T>& other);

    ~LookupTableIterator();

    LookupTableIterator<T>& operator=(const LookupTableIterator<T>& other);

    bool operator!=(const LookupTableIterator<T>& other)
    {
        assert(other.table_ == 0);

        return (it_ != end_);
    }

    LookupTableIterator<T>& operator++() { ++it_; return *this; }

    T& operator*() { return *it_; }

private:
    const LookupTable<T>* table_;
    typename std::vector<T>::iterator it_;
    typename std::vector<T>::iterator end_;

    friend class LookupTable<T>;
};

template <typename T>
LookupTableIterator<T>::LookupTableIterator(const LookupTable<T>* table,
        typename std::vector<T>::iterator it, typename std::vector<T>::iterator end)
    : table_(table), it_(it), end_(end) {}

template <typename T>
LookupTableIterator<T>::LookupTableIterator(const LookupTable<T>* table)
    : table_(table), it_(), end_() {}

template <typename T>
LookupTableIterator<T>::LookupTableIterator(const LookupTableIterator<T>& other)
    : table_(0), it_(), end_()
{
    LookupTableIterator<T>& self = *this;

    self.table_ = other.table_;
    self.it_ = other.it_;
    self.end_ = other.end_;
}

template <typename T>
LookupTableIterator<T>::~LookupTableIterator() {}

template <typename T>
LookupTableIterator<T>& LookupTableIterator<T>::operator=(const LookupTableIterator<T>& other)
{
    LookupTableIterator<T>& self = *this;

    if (&self == &other)
        return self;

    self.table_ = other.table;
    self.it_ = other.it_;
    self.end_ = other.end_;

    return self;
}

} // namespace cope

#endif // cope_utils_LookupTableIterator_H
