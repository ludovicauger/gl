/// @file   NearestNeighbourInterpolator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/utils/NearestNeighbourInterpolator.h"

#include <cmath>
#include <limits>
#include <algorithm>
#include <vector>

using namespace std;

namespace cope {

template <typename Container, typename Traits>
NearestNeighbourInterpolator<Container, Traits>::NearestNeighbourInterpolator(const_iterator xb,
        const_iterator xe, const_iterator yb)
  : xb_(xb),
    xe_(xe),
    yb_(yb)
{}

template <typename Container, typename Traits>
typename Traits::value_type NearestNeighbourInterpolator<Container, Traits>::operator()
    (typename Traits::value_type x) const
{
    const_iterator xi = upper_bound(xb_ + 1, xe_, x);
    --xi;
    const_iterator yi = yb_ + (xi - xb_); 

    const double& x1 = *xi;
    const double& y1 = *yi;
    const double& x2 = *(++xi);
    const double& y2 = *(++yi);
    const double mu = (x - x1) / (x2 - x1);

    return mu <= 0.5 ? y1 : y2;
}

// Explicit template instantiations for the most common container types.

template class NearestNeighbourInterpolator<double*>;
template class NearestNeighbourInterpolator<double[]>;
template class NearestNeighbourInterpolator<std::vector<double> >;

} // namespace cope
