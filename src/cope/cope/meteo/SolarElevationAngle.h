/// @file   SolarElevationAngle.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef SOLAR_ELEVATION_ANGLE_H_
#define SOLAR_ELEVATION_ANGLE_H_

/*! Computes solar elevation angle.
 *  
 *  This class is used to compute the solar elevation angle, that is, the angle
 *  between the geometric centre of the sun's disc and the idealized horizont.
 *  The angle is computed using the approximate formula
 *
 *  \f$ sin(\Theta_e) = \sin(\omega) \sin(\delta) \sin(\Phi) + \sin(\delta) \sin(\Phi) \f$
 *
 *  where
 *
 *  - \f$ \Theta_e \f$ is the solar elevation angle
 *  - \f$ \omega \f$ is the hour angle
 *  - \f$ \delta \f$ is the sun declination
 *  - \f$ \Phi \f$ is the local latitude
 *
 *  @ingroup meteo
 */
class SolarElevationAngle
{
public:
    SolarElevationAngle() {}
    ~SolarElevationAngle() {}

    /*! Returns solar elevation angle in degress.
     *
     *  Note that the caller must assure that provided arguments are all valid.
     *
     *  @param month month of of the year
     *  @param day   day of the month
     *  @param hour  hour of the day
     *  @param lat   latitude in degrees
     *  @param lon   longitude in degrees
     */
    double operator()(int month, int day, int hour, double lat, double lon) const;

    // Returns solar elevation angle in degress.
    // double operator()(const DateTime& dateTime, const Location& location) const;

private:
    static const double pi;
    static const double twoPi;
    static const double degToRad;
};
                                                      
#endif // SOLAR_ELEVATION_ANGLE_H_                    
