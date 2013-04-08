/// @file   IcaoStandardAtmosphere.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_meteo_IcaoStandardAtmosphere_H
#define cope_meteo_IcaoStandardAtmosphere_H

namespace cope {

/*! The ICAO Standard Atmosphere.
 * 
 *  The ICAO Standard Atmosphere has a constant lapse rate of 6.5K/km up to
 *  11km with a reference temperature of 288.15K at 1013.25hPa and an
 *  isothermal atmosphere T=216.65K above 11km. The ICAO Standard Atmosphere
 *  does not contain water vapour.
 * 
 *  @note The exact formulation and constants (@b A, @b B, @b C) previously
 *  used by ECMWF's operational data extraction programs are reproduced here.
 * 
 *  @see StandardPressureLevels and StandardPressureLayers.
 * 
 *  @ingroup meteo
 */
class IcaoStandardAtmosphere
{
public:
    /// Default constructor.

    IcaoStandardAtmosphere();

    /// Default destructor.

    virtual ~IcaoStandardAtmosphere();

    /// Returns pressure at given height.
    /// @param height Height in meters.
    /// @returns Pressure in Pa.

    static double pressureAtHeight(double height);

    /// Returns height at given pressure level.
    /// @param pressure Pressure in Pa.
    /// @returns Height in meters.
    /// @warning Not tested.

    static double heightAtPressure(double pressure);

    /// Returns temperature at given height.
    /// @param height Height in meters.
    /// @returns Temperature in K.
    /// @warning Not tested.

    static double temperatureAtHeight(double height);

    /// Returns temperature at given pressure level.
    /// @param pressure Pressure in Pa.
    /// @returns Temperature in K.
    /// @warning Not tested.

    static double temperatureAtPressure(double pressure);

private:
    static const double REFERENCE_PRESSURE;
    static const double REFERENCE_TEMPERATURE;
    static const double REFERENCE_HEIGHT;
    static const double PRESSURE_AT_11KM;
    static const double TEMPERATURE_AT_11KM;
    static const double HEIGHT_AT_11KM;
    static const double LAPSE_RATE;
    static const double A;
    static const double B;
    static const double C;
};

} // namespace cope

#endif // cope_meteo_IcaoStandardAtmosphere_H
