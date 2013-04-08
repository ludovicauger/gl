/// @file   Sensor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_Sensor_H
#define cope_columns_Sensor_H

namespace cope {

/// Describes @c sensor column.
/// @ingroup columns

class Sensor
{
public:
    enum Code {
        HIRS = 0,
        MSU = 1,
        SSU = 2,
        AMSUA = 3,
        AMSUB = 4,
        SSMI = 6,
        VTPR1 = 7,
        VTPR2 = 8,
        TMI = 9,
        SSMIS = 10,
        AIRS = 11,
        MODIS = 13,
        MHS = 15,
        IASI = 16,
        AMSRE = 17,
        MIRAS = 18,
        ATMS = 19,
        MVIRI = 20,
        SEVIRI = 21,
        IMAGER = 22,
        MTSATIMG = 24,
        VISSR = 25,
        WINDSAT = 30,
        MWTS = 40,
        MWHS = 41,
        IRAS = 42,
        MWRI = 43,
        MOPITT = 90,
        GPS = 102,
        IGOR = 103,
        SCATT = 150,
        MIPAS = 161,
        GOME = 170,
        GOMOS = 172,
        MERIS = 174,
        SCIAMACHY = 175,
        ASCAT = 190,
        GRAS = 202,
    };

    /// Returns the column name.
    static const char* columnName() { return "sensor"; }
};

} // namespace cope

#endif // cope_columns_Sensor_H
