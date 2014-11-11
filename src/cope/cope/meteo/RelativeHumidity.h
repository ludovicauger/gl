/// @file   RelativeHumidity.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_meteo_RelativeHumidity_H
#define cope_meteo_RelativeHumidity_H

#include "cope/meteo/Buck1981.h"

namespace cope {

/*! Computes relative humidity.
 * 
 *  The RelativeHumidity class template is a binary functor which computes
 *  relative humidity providing the dew point @e Td (K) and the temperature
 *  @e T (K). The relative humidity is computed as a ratio of the corresponding
 *  water vapour saturation pressures <em>e</em>(<em>Td</em>) and <em>e</em>(<em>T</em>).
 * 
 *  @tparam SaturationPressure an unary functor implementing computation of
 *  saturation water vapour pressure @e e (Pa) as a function of temperature @e T (K)
 * 
 *  @see Buck1981
 * 
 *  @ingroup meteo
 */
template <typename SaturationPressure>
class RelativeHumidity : public std::binary_function<double, double, double>
{
public:
    /// Default constructor.
    RelativeHumidity(SaturationPressure e = SaturationPressure())
      : e_(e)
    {}

    /// Returns relative humidity for the given temperature @e T (K) and dew point @e Td (K).
    /// @param T temperature (K)
    /// @param Td dew point (K)
    /// @return relative humidity (1)
    double operator()(double T, double Td) const
    {
        return e_(Td) / e_(T);
    }

private:
    SaturationPressure e_;
};

/*! Computes relative humidity.
 * 
 *  This is a RelativeHumidity template class specialization which provides
 *  an optimized computation of relative humidity for the Buck1981 saturation
 *  pressure method.
 * 
 *  @ingroup meteo
 */
template <>
class RelativeHumidity<Buck1981> : public std::binary_function<double, double, double>
{
public:
    /// Returns relative humidity for the given temperature @e T (K) and dew point @e Td (K).
    /// @param T temperature (K)
    /// @param Td dew point (K)
    /// @return relative humidity (1)
    double operator()(double T, double Td) const
    {
        return exp(Buck1981::a3 * ((Td - Buck1981::To) / (Td - Buck1981::a4) -
               (T - Buck1981::To) / (T - Buck1981::a4)));
    }
};

} // namespace cope

#endif // cope_meteo_RelativeHumidity_H
