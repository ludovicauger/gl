/// @file   LinearInterpolator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/utils/LinearInterpolator.h"

#include <cmath>
#include <limits>
#include <algorithm>
#include <vector>

using namespace std;

namespace cope {

template <typename Container, typename Traits>
LinearInterpolator<Container, Traits>::LinearInterpolator(const_iterator xb,
        const_iterator xe, const_iterator yb)
  : xb_(xb),
    xe_(xe),
    yb_(yb)
{}

template <typename Container, typename Traits>
typename Traits::value_type LinearInterpolator<Container, Traits>::operator()
    (typename Traits::value_type x) const
{
    const_iterator xi = xb_ + 1;
    for (; xi != (xe_-1) && *xi <= x; ++xi);
    --xi;
    const_iterator yi = yb_ + (xi - xb_); 

    const value_type& x1 = *xi;
    const value_type& y1 = *yi;
    const value_type& x2 = *(++xi);
    const value_type& y2 = *(++yi);

    if (abs(x - x1) < numeric_limits<value_type>::epsilon())
        return y1;

    if (abs(x - x2) < numeric_limits<value_type>::epsilon())
        return y2;

    return y1 + (y2 - y1) / (x2 - x1) * (x - x1);
}

// Explicit template instantiations for the most common container types.

template class LinearInterpolator<double*>;
template class LinearInterpolator<double[]>;
template class LinearInterpolator<std::vector<double> >;

} // namespace cope
