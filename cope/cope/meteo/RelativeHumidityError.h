/// @file   RelativeHumidityError.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_meteo_RelativeHumidityError_H
#define cope_meteo_RelativeHumidityError_H

#include <functional>

namespace cope {

/*! Estimates relative humidity observation error.
 * 
 *  The RelativeHumidityError estimates the observation error of relative humidity
 *  at the given air temperature @e T (K).
 * 
 *  @ingroup meteo
 */
class RelativeHumidityError : public std::unary_function<double, double>
{
public:
    /// Returns relative humidity observation error.
    /// @param T air temperature (K)
    /// @return estimated observation error of relative humidity (1)
    double operator()(double T) const
    {
        return min(0.18, max(0.06, -0.0015 * T + 0.54));
    }
};

} // namespace cope

#endif // cope_meteo_RelativeHumidityError_H
