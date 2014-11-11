/// @file   ByteSwap.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef COPE_UTILS_BYTESWAP_H_
#define COPE_UTILS_BYTESWAP_H_
#pragma once

#include <stdint.h>

namespace cope {

template <typename T, size_t N = sizeof(T)>
struct ByteSwap
{
    T operator()(T value) const
    {
        char* v = reinterpret_cast<char*>(&value);
        for (size_t i = 0; i < N / 2; ++i)
            std::swap(v[i], v[N - i - 1]);
    }
};

template <typename T>
struct ByteSwap<T, 1>
{
    T operator()(T value) const
    {
        return value;
    }
};

template <typename T>
struct ByteSwap<T, 2>
{
    T operator()(T value) const
    {
        uint16_t& v = reinterpret_cast<uint16_t&>(value);
        return ((v >> 8) & 0XFF) | ((v & 0XFF) << 8);
    }
};

template <typename T>
struct ByteSwap<T, 4>
{
    T operator()(T value) const
    {
        uint32_t& v = reinterpret_cast<uint32_t&>(value);
        return ((v & 0XFF000000) >> 24) |
               ((v & 0X00FF0000) >>  8) |
               ((v & 0X0000FF00) <<  8) |
               ((v & 0X000000FF) << 24);
    }
};

template <typename T>
struct ByteSwap<T, 8>
{
    T operator()(T value) const
    {
        uint64_t& v = reinterpret_cast<uint64_t&>(value);
        return ((v & 0XFF00000000000000ULL) >> 56) |
               ((v & 0X00FF000000000000ULL) >> 40) |
               ((v & 0X0000FF0000000000ULL) >> 24) |
               ((v & 0X000000FF00000000ULL) >>  8) |
               ((v & 0X00000000FF000000ULL) <<  8) |
               ((v & 0X0000000000FF0000ULL) << 24) |
               ((v & 0X000000000000FF00ULL) << 40) |
               ((v & 0X00000000000000FFULL) << 56);
    }
};

} // namespace cope

#endif // COPE_UTILS_BYTESWAP_H_
