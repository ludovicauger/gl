/// @file   MakeMap.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef MakeMap_H_
#define MakeMap_H_

#include <map>

namespace cope {

/*! Creates a map from one or more key value pairs.
 *
 *  @code
 *  std::map<std::string, int> m;
 *  m = MakeMap<std::string, int>("one", 1)("two", 2)("three", 3);
 *  @endcode
 *
 *  @note This class will become obsolete with C++11 standard
 *  and its initializer lists.
 *  
 *  @ingroup utils
 */
template <typename K, typename T>
class MakeMap
{
public:
    MakeMap(const K& key, const T& value)
    {
        map_[key] = value;
    }

    MakeMap<K, T>& operator()(const K& key, const T& value)
    {
        map_[key] = value;
        return *this;
    }

    operator std::map<K, T>()
    {
        return map_;
    }

private:
    std::map<K, T> map_;
};

} // namespace cope

#endif // MakeMap_H_

