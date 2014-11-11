/// @file   CodeType.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_CodeType_H
#define cope_columns_CodeType_H

namespace cope {

/// Describes @c codetype column.
/// @ingroup columns

class CodeType
{
public:
    enum Code
    {
        // --- SYNOP code types

        // SRSCD = 11,  // Manual Land SYNOP
        MANUAL_LAND_SYNOP = 11,  // Manual Land SYNOP

        // ATSCD = 14,  // Automatic Land SYNOP
        AUTOMATIC_LAND_SYNOP   = 14,  // Automatic Land SYNOP

        // SHSCD = 21,  // SYNOP-SHIP
        SHIP_SYNOP = 21,  // SYNOP-SHIP

        // ABSCD = 22,  // Abbreviated SYNOP-SHIP
        ABBREV_SHIP_SYNOP = 22,  // Abbreviated SYNOP-SHIP

        // SHRED = 23,  // SYNOP-SHRED
        REDUCED_SHIP_SYNOP = 23,  // SYNOP-SHRED

        // ATSHS = 24,  // Automatic SYNOP-SHIP
        AUTOMATIC_SHIP_SYNOP = 24,  // Automatic SYNOP-SHIP

        // SYRCD   = 15,  // French SYNOP Automatic Land (SYNOR Report)
        SYNOR   = 15,  // French SYNOP Automatic Land (SYNOR Report)

        // RADOH         = 16,  // French RADOME
        FRENCH_RADOME = 16,  // French RADOME

        METAR   = 140, // METAR

        // PGPS = 110, // Ground-based GPS
        GROUND_BASED_GPS = 110, // Ground-based GPS

        // --- AIREP code types

        CODAR   = 41,  // CODAR Report
        AIREP   = 141, // AIREP Aircraft Report

        // SIMAI             = 142, // Simulated AIREP Report
        SIMULATED_AIREP   = 142, // Simulated AIREP Report

        AMDAR   = 144, // AMDAR Aircraft Report
        ACARS   = 145, // ACARS Aircraft Report
        COLBA   = 241, // COLBA REPORT

        // --- SATOB code types

        // STBCD   =  88, // SATOB Report
        SATOB   =  88, // SATOB Report

        // STB86       = 89, // High Res. Vis Wind SATOB Report
        HIGHRES_VIS_WIND = 89, // High Res. Vis Wind SATOB Report

        // STB87 = 90, // SATOB Atmospheric Motion Vector
        AMV   = 90, // SATOB Atmospheric Motion Vector

        SST     = 188, // SST Report
        
        // --- DRIBU code types

        BATHY   =  63, // BATHY Buoy Report
        TESAC   =  64, // TESAC Buoy Report

        // DERS1         = 160, // ERS1 as DRIBU
        ERS1_AS_DRIBU = 160, // ERS1 as DRIBU

        DRIBU   = 165, // DRIBU Buoy Report

        // --- TEMP code types

        // LDTCD     = 35, // TEMP Land Report
        LAND_TEMP = 35, // TEMP Land Report

        // SHTCD     = 36, // TEMP SHIP Report
        SHIP_TEMP = 36, // TEMP SHIP Report

        // MBTMP       = 37, // Mobile TEMP Report
        MOBILE_TEMP = 37, // Mobile TEMP Report

        ROCOB = 39, // ROCOB TEMP Rocket Report

        // ROCSH      = 40, // ROCOB SHIP Rocket Report
        SHIP_ROCOB = 40, // ROCOB SHIP Rocket Report

        // TDROP         = 135, // TEMP Dropsonde Report
        DROPSOND_TEMP = 135, // TEMP Dropsonde Report

        // SIMTE = 137, // Simulated TEMP Station Report
        SIMULATED_TEMP = 137, // Simulated TEMP Station Report

        // --- PILOT code types

        // LDPCD      = 32, // PILOT Land Report
        LAND_PILOT = 32, // PILOT Land Report

        // SHPCD      = 33, // PILOT SHIP Report
        SHIP_PILOT = 33, // PILOT SHIP Report

        // WPPCD   = 34,  // American Wind Profiler
        AMERICAN_WIND_PROFILER = 34, // American Wind Profiler

        // JWPPCD  = 131, // Japanese Wind Profiler
        JAPANESE_WIND_PROFILER = 131, // Japanese Wind Profiler

        // EWPPCD  = 134, // European Wind Profiler
        EUROPEAN_WIND_PROFILER = 134, // European Wind Profiler

        // DWLPCD  = 187, // Doppler Wind Lidar
        DOPPLER_WIND_LIDAR = 187, // Doppler Wind Lidar

        // --- SATEM code types

        // STMCD   =  86, // SATEM REPORT
        SATEM   =  86, // SATEM REPORT

        // STTOV   = 184, // High Resolution Simulated TOVS
        HIGHRES_SIMULATED_TOVS = 184, // High Resolution Simulated TOVS

        // STDWL   = 185, // High Resolution Simulated DWL
        HIGHRES_SIMULATED_DWL = 185, // High Resolution Simulated DWL

        STOVS   = 186, // High Resolution Sattelite Report
        // HIGHRES_SATEM = 186, // High Resolution Sattelite Report


        GTSTB   = 200, // GTS BUFR 250 KM SATEM Report (250 KM TEMP AND HUM PROFILES)
        GTS_BUFR_SATEM_250KM = 200, // GTS BUFR 250 KM SATEM Report (250 KM TEMP AND HUM PROFILES)

        GTST1   = 201, // GTS BUFR SATEM Clear Radiance Re
        GTS_BUFR_SATEM_CLEAR_RADIANCE = 201, // GTS BUFR SATEM Clear Radiance

        GTST2   = 202, // GTS BUFR Retr. Prof. and clear radiances

        //GTHRB   = 210, // Level 1C Calibrated Radiances
        //ATOVS   = 210, // Level 1C Calibrated Radiances
        LEVEL_1C_RADIANCES = 210, // Level 1C Calibrated Radiances

        GTHR1   = 211, // Rtovs Clear Radiances and Retr.
        RTOVS   = 211, // Rtovs Clear Radiances and Retr.

        GTHR2   = 212, // TOVS Clear Radiances and Retr.
        TOVS   = 212, // TOVS Clear Radiances and Retr.

        SSMI    = 215, // SSMI or TRMM Report
        //STRO3   = 206, // Retrieved ozone layers report
        RETRIEVED_ATMOSPHERIC_CONSTITUENTS = 206,
        SMOS    = 400, // SMOS level 1C L-band radiances
        TCWC    = 214, // TCWC (MERIS) Report

        // PAOB code types

        // PABCD  = 180, // PAOB Report
        PAOB   = 180, // PAOB Report

        TYPHO   = 181, // TYPHO Report

        // SCATT code types

        // SCAT1 = 8, // ESA's ERS-1 Scatterometer (old)
        ERS1_SCAT  = 8, // ESA's ERS-1 Scatterometer (old)

        // SCAT2 = 122, // ESA's ERS-2 Scatterometer
        ERS2_SCAT  = 122, // ESA's ERS-2 Scatterometer

        // SCAT3 = 139, // EUMETSAT's Metop Advanced Scatterometer
        ASCAT = 139, // EUMETSAT's Metop Advanced Scatterometer

        // SCAT4   = 300, // NASA's ADEOS-1 Scatterometer
        NSCAT   = 300, // NASA's ADEOS-1 Scatterometer

        // SCAT5    = 301, // NASA's Quik Scatterometer
        QUIKSCAT = 301, // NASA's Quik Scatterometer

        // SCAT6          = 302, // ISRO's Oceansat-2 Scatterometer
        OCEANSAT2_SCAT = 302, // ISRO's Oceansat-2 Scatterometer

        // LIMB code types

        // GPSRO   = 250, // GPS Radio Occulation
        GPS_RADIO_OCCULATION = 250, // GPS Radio Occulation

        // LRAD    = 251, // Limb radiances
        LIMB_RADIANCES = 251, // Limb radiances

        // RADAR code types

        RADAR   =  13, // RADAR, meteorological radar
        RADAR1  =   2, // RADAR 1

        // GBRADAR code types

        // GBRAD   =  14, // Ground-based precip composites
        GROUND_BASED_RADAR = 14, // Ground-based precip composites

        // RADRR = 3, // Radar rain rate
        RADAR_RAIN_RATE = 3, // Radar rain rate
    };

    /// Returns the column name.
    static const char* columnName() { return "codetype"; }
};

} // namespace cope

#endif // cope_columns_CodeType_H
