/// @file   FunctionLookupTable.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_FunctionLookupTable_H
#define cope_utils_FunctionLookupTable_H

#include <algorithm>
#include <cassert>
#include <limits>
#include <cmath>
#include <vector>
#include <iterator>

#include "oda.h"

#include "cope/utils/LinearInterpolator.h"
#include "cope/utils/NearestNeighbourInterpolator.h"

namespace cope {

/*! Function lookup table.
 * 
 *  The FunctionLookupTable is an approximation of a function y=f(x) at given
 *  set of discrete points.
 * 
 *  @tparam I Interpolation method (default LinearInterpolator).
 *  @tparam E Extrapolation method (default NearestNeighbourInterpolator).
 * 
 *  @ingroup utils
 */
template <typename I = LinearInterpolator<std::vector<double> >,
          typename E = NearestNeighbourInterpolator<std::vector<double> > >
class FunctionLookupTable
{
public:

    /// Creates an empty lookup table.
    /// An empty lookup table always evaluates to missing value.

    FunctionLookupTable(double missingValue = odb::MISSING_VALUE_REAL);

    /// Creates a new lookup table providing iterators to @c x and @c y data values.
    ///
    /// @param xFirst iterator to the first @c x data position
    /// @param xLast  iterator to the last @c x data position
    /// @param yFirst iterator to the first @c y data position
    /// @param missingValue value indicating missing data
    ///
    /// @tparam XIterator iterator on @c x data values
    /// @tparam YIterator iterator on @c y data values

    template <typename XIterator, typename YIterator>
    FunctionLookupTable(XIterator xFirst, XIterator xLast, YIterator yFirst,
                        double missingValue = odb::MISSING_VALUE_REAL);

    /// Creates a copy of other lookup table.

    FunctionLookupTable(const FunctionLookupTable& other);

    /// Default destructor.

    virtual ~FunctionLookupTable();

    /// Returns the number of data points in the lookup table.
    size_t size() const { return x_.size(); }

    /// Returns a reference to the element at position x in the lookup table.
    /// @param  x  Position of an element in the lookup table.
    ///
    /// @return The element of the lookup table at specified position.

    double operator()(double x) const;

    /// Assigns a copy of other lookup table as a new content.
    FunctionLookupTable<I, E>& operator=(const FunctionLookupTable<I, E>& other);

    FunctionLookupTable<I, E>& operator*=(double scaleFactor);

    FunctionLookupTable<I, E>& operator*=(const FunctionLookupTable<I, E>& other);

private:

    enum DataSpacing
    {
        EVEN,
        UNEVEN,
    };

    void detectDataSpacing();

    /// Multiplication operator.
    friend FunctionLookupTable operator*(FunctionLookupTable other, double value)
    {
        std::transform(other.y_.begin(), other.y_.end(), other.y_.begin(),
                       std::bind2nd(std::multiplies<double>(), value));

        return other;
    }

    std::vector<double> x_;
    std::vector<double> y_;
    I i_;
    E e_;
    double missingValue_;
};

template <typename I, typename E>
FunctionLookupTable<I, E>::FunctionLookupTable(double missingValue)
  : x_(0),
    y_(0),
    i_(x_.begin(), x_.end(), y_.begin()),
    e_(x_.begin(), x_.end(), y_.begin()),
    missingValue_(missingValue)
{}

template <typename I, typename E>
template <typename XIterator, typename YIterator>
FunctionLookupTable<I, E>::FunctionLookupTable(XIterator xFirst, XIterator xLast,
    YIterator yFirst, double missingValue)
  : x_(xFirst, xLast),
    y_(yFirst, yFirst + std::distance(xFirst, xLast)),
    i_(x_.begin(), x_.end(), y_.begin()),
    e_(x_.begin(), x_.end(), y_.begin()),
    missingValue_(missingValue)
{}

template <typename I, typename E>
FunctionLookupTable<I, E>::FunctionLookupTable(const FunctionLookupTable& other)
  : x_(other.x_),
    y_(other.y_),
    i_(x_.begin(), x_.end(), y_.begin()),
    e_(x_.begin(), x_.end(), y_.begin()),
    missingValue_(other.missingValue_)
{}

template <typename I, typename E>
FunctionLookupTable<I, E>::~FunctionLookupTable() {}

template <typename I, typename E>
void FunctionLookupTable<I, E>::detectDataSpacing()
{
    int dataSpacing = EVEN;
    double prevDelta = x_[1] - x_[0];

    for (size_t i = 1; i < x_.size(); ++i)
    {
        assert(x_[i-1] < x_[i]);
        double nextDelta = x_[i] - x_[i-1];

        //if (std::abs(nextDelta - prevDelta) > std::numeric_limits<double>::epsilon())
        {
            dataSpacing = UNEVEN;
            return;
        }

        prevDelta = nextDelta;
    }
}

template <typename I, typename E>
double FunctionLookupTable<I, E>::operator()(double x) const
{
    return x_.size() > 0 ? x >= x_[0] && x <= x_[x_.size()-1] ?
            i_(x) : e_(x) : missingValue_;
}

template <typename I, typename E>
FunctionLookupTable<I, E>& FunctionLookupTable<I, E>::operator=(
    const FunctionLookupTable<I, E>& other)
{
    FunctionLookupTable<I, E>& self = *this;

    if (&self  == &other)
        return self;

    self.x_ = other.x_;
    self.y_ = other.y_;
    self.i_= I(x_.begin(), x_.end(), y_.begin());
    self.e_ = E(x_.begin(), x_.end(), y_.begin());
    self.missingValue_ = other.missingValue_;

    return self;
}

template <typename I, typename E>
FunctionLookupTable<I, E>& FunctionLookupTable<I, E>::operator*=(double value)
{
    std::transform(y_.begin(), y_.end(), y_.begin(),
                   std::bind2nd(std::multiplies<double>(), value));
    return *this;
}

template <typename I, typename E>
FunctionLookupTable<I, E>& FunctionLookupTable<I, E>::operator*=(
    const FunctionLookupTable<I, E>& other)
{
    std::transform(y_.begin(), y_.end(), other.y_.begin(), y_.begin(),
                   std::multiplies<double>());
    return *this;
}

} // namespace cope

#endif // cope_utils_FunctionLookupTable_H
