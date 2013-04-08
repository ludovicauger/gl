/// @file   ObsGroup.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_ObsGroup_H
#define cope_columns_ObsGroup_H

namespace cope {

/// Describes @c groupid column.
/// @ingroup columns

class ObsGroup
{
public:
    enum Code
    {
        /// High-resolution Infrared Radiation Sounder
        HIRS = 1,

        /// Advanced Microwave Sounding Unit-A
        AMSUA = 2,

        /// Advanced Microwave Sounding Unit-B
        AMSUB = 3,

        /// Microwave Humidity Sounder
        MHS = 4,

        /// Geostationary satellites
        GEOS = 5,

        /// Rainfall estimation algorithm using satellite imagery
        RESAT = 6,

        /// MEdium Resolution Imaging Spectrometer
        MERIS = 7,

        /// GPS radio occulations
        GPSRO = 8,

        /// Satellite observations
        SATOB = 9,

        /// Scatterometers
        SCATT = 10,

        /// Special Sensor Microwave Imager (allsky)
        SSMI_ALLSKY = 11,

        /// Infrared Atmosheric Sounding Interferometer
        IASI = 12,

        /// Atmospheric Infrared Sounder (NASA-Aqua)
        AIRS = 13,

        /// Special Sensor Microwave Imager/Sounder (allsky)
        SSMIS_ALLSKY = 14,

        /// TRMM Microwave Imager
        TMI_ALLSKY= 15,

        /// Advanced Microwave Scanning Radiometer for EOS (allsky)
        AMSRE_ALLSKY = 16,

        /// Conventional observations
        CONV = 17,

        /// Conventional surface observations
        SURFCONV = 18,

        /// Soil Moisture and Ocean Salinity satellite (ESA)
        SMOS = 19,

        /// A joint NOAA/DoD/NASA demonstration project intended to measure
        /// ocean surface wind speed and wind direction from space using
        /// polarimetric radiometer.
        WINDSAT_ALLSKY = 20,

        /// Special Sensor Microwave Imager
        SSMI = 21,

        /// Advanced Microwave Sounding Unit-A (allsky)
        AMSUA_ALLSKY = 22,

        /// Advanced Microwave Scanning Radiometer for EOS
        AMSRE = 23,

        /// TRMM Microwave Imager
        TMI = 24,

        /// Special Sensor Microwave Imager/Sounder
        SSMIS = 25,

        /// Ground-based radars
        GBRADAR = 26,

        /// MicroWave Humidity Sounder
        MWHS = 27,

        /// MicroWave Temperature Sounder
        MWTS = 28,

        /// MicroWave Radiation Imager (allsky)
        MWRI_ALLSKY = 29,

        /// InfraRed Astronomical Satellite
        IRAS = 30,

        /// Microwave Sounding Unit
        MSU = 31,

        /// Stratospheric Sounding Unit
        SSU = 32,

        /// Vertical Temperature Profile Radiometer 1
        VTPR1 = 33,

        /// Vertical Temperature Profile Radiometer 2
        VTPR2 = 34,

        /// Reserved for testing purposes
        TEST = 99
    };

    /// Returns the column name.
    static const char* columnName() { return "groupid"; }
};

} // namespace cope

#endif // cope_columns_ObsGroup_H
