/// @file   MakeVector.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef MakeVector_H_
#define MakeVector_H_

#include <vector>

namespace cope {

/*! Creates a vector from one or more values.
 *
 *  @code
 *  std::vector<double> v = MakeVector<double>(1.0)(2.0)(3.0);
 *  @endcode
 *
 *  @note This class will become obsolete with C++11 standard
 *  and its initializer lists.
 *  
 *  @ingroup utils
 */
template <typename T>
class MakeVector
{
public:
    MakeVector(const T& value)
    {
        vector_.push_back(value);
    }

    MakeVector<T>& operator()(const T& value)
    {
        vector_.push_back(value);
        return *this;
    }

    operator std::vector<T>()
    {
        return vector_;
    }

private:
    std::vector<T> vector_;
};

} // namespace cope

#endif // MakeVector_H_
