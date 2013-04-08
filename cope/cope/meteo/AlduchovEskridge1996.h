/// @file   AlduchovEskridge1996.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_meteo_AlduchovEskridge1996_H
#define cope_meteo_AlduchovEskridge1996_H

#include <cmath>
#include <functional>

namespace cope {

/*! Computes saturation water vapour pressure over ice.
 * 
 *  The AlduchovEskridge1996 is an unary functor class implementing method to
 *  compute saturation water vapour pressure over ice according to Alduchov
 *  and Eskridge (1996).
 * 
 *  @par Referencies:
 * 
 *  Alduchov, O. A. and Eskridge, R. E. (1996). Improved Magnus form approximation
 *  of saturation vapor pressure. <em>J. Appl. Meteorol.</em>, <b>35</b>, 601-609. 
 * 
 *  @see Buck1981, RelativeHumidity
 *
 *  @ingroup meteo
 */
class AlduchovEskridge1996 : public std::unary_function<double, double>
{
public:
    /// Returns saturation pressure @e e (Pa) at the given temperature @e T (K).
    double operator()(double T) const;

private:
    static const double a1;
    static const double a3;
    static const double a4;
    static const double To;
};

inline double AlduchovEskridge1996::operator()(double T) const
{
    return a1 * exp(a3 * (T - To) / (T - a4));
}

} // namespace cope

#endif // cope_meteo_AlduchovEskridge1996_H
