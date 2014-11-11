/// @file   MissingValueHandler.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_MissingValueHandler_H
#define cope_utils_MissingValueHandler_H

#include <functional>
#include "oda.h"

namespace cope {

/// Handles missing values.
///
/// The MissingValueHandler template is an unary adaptor which enables
/// proper handling of missing values for provided @p Functor classes.
///
/// @tparam Functor unary/binary functor to be adapted for missing value handling

template <typename Functor>
class MissingValueHandler
{
public:
    /// Adapts given unary @p functor to handle @p missingValues.
    MissingValueHandler(const Functor& functor, double missingValue = odb::MISSING_VALUE_REAL)
      : functor_(functor),
        missingValue_(missingValue)
    {}

    /// Returns the result of adapted @p functor.
    /// @param value argument passed to the @p functor
    /// @return @p functor result if the @p value is @e not @p missingValue, otherwise @p missingValue
    double operator()(double value) const
    {
        return (value == missingValue_) ? missingValue_ : functor_(value);
    }

    /// Returns the result of adapted @p functor.
    /// @param firstValue the first argument passed to the @p functor
    /// @param secondValue the second argument passed to the @p functor
    /// @return @p functor result if both @p firstValue and @p second Value are
    /// @e not @p missingValue, otherwise @p missingValue
    double operator()(double firstValue, double secondValue) const
    {
        return (firstValue == missingValue_) || (secondValue == missingValue_)
            ? missingValue_ : functor_(firstValue, secondValue);
    }

private:
    const Functor functor_;
    const double missingValue_;
};

template <typename Functor>
MissingValueHandler<Functor> handleMissingValue(const Functor& functor, double missingValue = odb::MISSING_VALUE_REAL)
{
    return MissingValueHandler<Functor>(functor, missingValue);
}

} // namespace cope

#endif // cope_utils_MissingValueHandler_H
