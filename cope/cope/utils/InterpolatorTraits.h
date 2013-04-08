/// @file   cope/utils/InterpolatorTraits.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_InterpolatorTraits_H
#define cope_utils_InterpolatorTraits_H

#include <vector>

namespace cope {

/// Provides specific container traits needed by interpolation methods.
/// @see Interpolator
/// @ingroup utils

template <typename Container>
struct InterpolatorTraits
{
    typedef typename Container::value_type value_type;
    typedef typename Container::const_iterator const_iterator;
};

/// Template specialization for the @c float* type containers.

template <>
struct InterpolatorTraits<float*>
{
    typedef float value_type;
    typedef const float* const_iterator;
};

/// Template specialization for the @c float[] type containers.

template <>
struct InterpolatorTraits<float[]>
{
    typedef float value_type;
    typedef const float* const_iterator;
};

/// Template specialization for the @c double* type containers.

template <>
struct InterpolatorTraits<double*>
{
    typedef double value_type;
    typedef const double* const_iterator;
};

/// Template specialization for the @c double[] type containers.

template <>
struct InterpolatorTraits<double[]>
{
    typedef double value_type;
    typedef const double* const_iterator;
};

// Explicit template instantiations for the most common container types.

template struct InterpolatorTraits<float*>;
template struct InterpolatorTraits<double*>;
template struct InterpolatorTraits<float[]>;
template struct InterpolatorTraits<double[]>;
template struct InterpolatorTraits<std::vector<float> >;
template struct InterpolatorTraits<std::vector<double> >;

} // namespace cope

#endif // cope_utils_IteratorTraits_H
