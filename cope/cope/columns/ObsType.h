/// @file   ObsType.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_ObsType_H
#define cope_columns_ObsType_H

namespace cope {

/// Describes @c obstype column.
/// @ingroup columns

class ObsType
{
public:
    enum Code
    {
        /// Surface synoptic observations (automatic or manual land stations and ships).
        /// Measured parameters are surface pressure, 2m temperature and
        /// relative humidity, 10m wind, precipitation, snow height and sea
        /// surface temperature if available.
        SYNOP = 1,

        /// Aircraft reports.
        /// Measured parameters are pressure (or flight altitude), wind and
        /// temperature.
        AIREP = 2,

        /// SATOB reports.
        /// Contains pressure, wind and temperature data derived from
        /// geostationary satellite imagery.
        SATOB = 3,

        /// Drifting buoys and/or ships.
        /// These reports provide surface pressure (at sea level pressure and/or
        /// station level pressure), 2m temperature and 10m winds.
        DRIBU = 4,

        /// Radiosonde reports.
        /// They provide measurements of pressure, wind, temperature and
        /// humidity at multiple levels.
        TEMP = 5,

        /// Balloons and profilers.
        /// These reports provide only winds at multiple height levels.
        PILOT = 6,

        /// Satellite soundings.
        /// These reports provide humidity and temperature vertical profiles
        /// retrieved from radiance measurements.
        SATEM = 7,

        //SMOS = 7, // XXX: Is this all right?

        /// Australian pseudo-observations.
        /// Contains pressure observations derived from satellite imagery.
        PAOB = 8,

        /// Scatterometers.
        /// Contains surface wind measurements from various existing scatterometers.
        SCATT = 9,

        /// Limb soundings
        LIMB = 10,

        /// Radars
        RADAR = 13,

        /// Ground-based radars
        GBRADAR = 14
    };

    /// Returns the column name.
    static const char* columnName() { return "obstype"; }
};

} // namespace cope

#endif // cope_columns_ObsType_H
