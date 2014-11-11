/// @file   Buck1981.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_meteo_Buck1981_H
#define cope_meteo_Buck1981_H

#include <cmath>
#include <functional>

namespace cope {

/*! Computes saturation water vapour pressure over liquid.
 * 
 *  The Buck1981 class is an unary functor implementing method to compute
 *  saturation water vapour pressure over liquid according to Buck (1981).
 *  
 *  @par Referencies:
 * 
 *  Buck, A. L. (1981). New equations for computing vapor pressure and enhancement
 *  factor. <em>J. Appl. Meteorol.</em>, <b>20</b>, 1527-1532. 
 * 
 *  @see AlduchovEskridge1996, RelativeHumidity
 *
 *  @ingroup meteo
 */
class Buck1981 : public std::unary_function<double, double>
{
public:
    /// Returns saturation pressure @e e (Pa) at the given temperature @e T (K).
    double operator()(double T) const
    {
        return a1 * ::exp(a3 * (T - To) / (T - a4));
    }

    static const double a1;
    static const double a3;
    static const double a4;
    static const double To;
};

} // namespace cope

#endif // cope_meteo_Buck1981_H
