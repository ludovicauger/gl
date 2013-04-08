/// @file   NearestNeighbourInterpolator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_NearestNeighbourInterpolator_H
#define cope_utils_NearestNeighbourInterpolator_H

#include "cope/utils/InterpolatorTraits.h"

namespace cope {

/*! Iterpolates values using the nearest-neighbour interpolation method.
 *
 *  @tparam Container container type holding the interpolation data
 *  @tparam Traits container traits used by interpolator
 *
 *  @ingroup utils
 */
template <typename Container, typename Traits = InterpolatorTraits<Container> >
class NearestNeighbourInterpolator
{
    /// Value type of the @p Container class.
    typedef typename Traits::value_type value_type;

    /// Const iterator of the @p Container class.
    typedef typename Traits::const_iterator const_iterator;
public:
    /// Argument type of the @c operator() member function.
    typedef typename Traits::value_type argument_type;

    /// Result type of the @c operator() member function.
    typedef typename Traits::value_type result_type;

    /// Creates a new nearest-neighbour interpolator.
    NearestNeighbourInterpolator(const_iterator xFirst, const_iterator xLast,
                       const_iterator yFirst);

    /// Interpolates @p y value for the given @p x value.
    /// @param x intermediate @p x value to be interpolated
    /// @returns interpolated @p y value
    result_type operator()(argument_type x) const;

private:
    const_iterator xb_;
    const_iterator xe_;
    const_iterator yb_;
};

} // namespace cope

#endif // cope_utils_NearestNeighbourInterpolator_H
