/// @file   VarNo.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_VarNo_H
#define cope_columns_VarNo_H

namespace cope {

/*! Describes @c varno column.
 *
 * @todo Shall we introducing new @c varno codes WIND_SPEED_AT_10M and WIND_DIRECTION_AT_10M
 * to be consistent with WIND_U_COMPONENT_AT_10M and WIND_V_COMPONENT_AT_10M?
 *
 * @ingroup columns
 */
class VarNo
{
public:
    enum Code
    {
        GEOPOTENTIAL = 1, ///< Geopotential height (m2/s2)
        TEMPERATURE_IN_UPPER_AIR = 2, ///< Upper air temperature (K)
        WIND_U_COMPONENT_IN_UPPER_AIR = 3, ///< Upper air wind u-component (m/s)
        WIND_V_COMPONENT_IN_UPPER_AIR = 4, ///< Upper air wind v-component (m/s)
        WIND_SHEAR = 5, ///< Wind shear (TODO)
        WIND_SHEAR_2 = 6, ///< Wind shear 2 (TODO)
        SPECIFIC_HUMIDITY = 7, ///< Specific humidity (kg/kg)
        VERTICAL_SPEED = 8, ///< Vertical speed (TODO)
        PWC = 9, ///< TODO
        SURFACE_TEMPERATURE = 11, ///< Surface temperature (K)
        SEA_WATER_TEMPERATURE = 12, ///< Sea water temperature (K)
        LAYER_RELATIVE_HUMIDITY = 19, ///< Relative humidity of given layer (1)
        RELATIVE_HUMIDITY_IN_UPPER_AIR = 29, ///< Upper air relative humidity (1)
        PRESSURE_TENDENCY = 30, ///< Pressure tendency (Pa/TODO)
        TEMPERATURE_AT_2M = 39, ///< Temperature at 2m (K)
        DEW_POINT_AT_2M = 40, ///< Dew point at 2m (K)
        WIND_U_COMPONENT_AT_10M = 41, ///< 10m wind u-component (m/s)
        WIND_V_COMPONENT_AT_10M = 42, ///< 10m wind v-component (m/s)
        VIRTUAL_TEMPERATURE = 56, ///< Virtual temperature (K)
        THICKNESS = 57, ///< TODO: Thickness of layer? What units?
        RELATIVE_HUMIDITY_AT_2M = 58, ///< 2m relative humidty (1)
        DEW_POINT_IN_UPPER_AIR = 59, ///< Upper air dew point (K)
        PAST_WEATHER = 60,
        PRESENT_WEATHER = 61,
        VISIBILITY = 62,
        TYPE_OF_HIGH_CLOUDS = 63,
        TYPE_OF_MIDDLE_CLOUDS = 64,
        TYPE_OF_LOW_CLOUDS = 65,
        CLOUD_BASE_HEIGHT = 66,
        LOW_CLOUD_AMOUNT = 67,
        ADDITIONAL_CLOUD_GROUP_HEIGHT = 68,
        ADDITIONAL_CLOUD_GROUP_TYPE = 69,
        ADDITIONAL_CLOUD_GROUP_AMOUNT = 70,
        SNOW_DEPTH = 71,
        STATE_OF_GROUND = 72,
        GROUND_TEMPERATURE = 73,
        SPECIAL_PHENOMENA1 = 74,
        SPECIAL_PHENOMENA2 = 75,
        ICE_CODE_TYPE = 76,
        ICE_THICKNESS = 77,
        ICE = 78,
        RAIN_DURATION = 79,
        RAINFALL_IN_6H = 80,
        MAX_TEMPERATURE = 81,
        SHIP_SPEED = 82,
        SHIP_DIRECTION = 83,
        WAVE_HEIGHT = 84,
        WAVE_PERIOD = 85,
        WAVE_DIRECTION = 86,
        GENERAL_CLOUD_GROUP = 87,
        RELATIVE_HUMIDITY_FROM_LOW_CLOUDS = 88,
        RELATIVE_HUMIDITY_FROM_MIDDLE_CLOUDS = 89,
        RELATIVE_HUMIDITY_FROM_HIGH_CLOUDS = 90,
        TOTAL_AMOUNT_OF_CLOUDS = 91,
        SNOWFALL_IN_6H = 92,
        SURFACE_PRESSURE = 110,
        WIND_DIRECTION_IN_UPPER_AIR = 111,
        WIND_SPEED_IN_UPPER_AIR = 112,
        BRIGHTNESS_TEMPERATURE = 119,
        RAW_RADIANCE = 120,
        CLOUD_AMOUNT_FROM_SATELLITE = 121,
        SIGMA_0 = 122,
        CLOUD_LIQUID_WATER = 123,
        AMBIGUOUS_V_COMPONENT = 124,
        AMBIGUOUS_U_COMPONENT = 125,
        SURFACE_WIND_DIRECTION = 126,
        SURFACE_WIND_SPEED = 127,
        ATM_PATH_DELAY_IN_SAT_SIGNAL = 128,
        CHARACTERISTIC_OF_PRESSURE_TENDENCY  = 130, // used in synoptic maps
        HEIGHT = 156,
        RADIO_OCCULTATION_BENDING_ANGLE = 162 ,
        PAST_WEATHER_2 = 160, // used in synoptic maps 
        LIMB_RADIANCES = 163 ,
        AEROSOL_OPTICAL_DEPTH_AT_0_55_MICRONS = 174 ,
        CLOUD_OPTICAL_DEPTH = 175,

        /// Ratio of fine mode to total aerosol optical depth at 0.55 microns (RAO).
        RAO = 176,

        AEROSOL_OPTICAL_DEPTH_MULTI_CHANNEL = 177,
        AEROSOL_REFLECTANCE_MULTI_CHANNEL = 178,
        NORMALIZED_SOIL_MOISTURE = 179,
        SOIL_MOISTURE = 180,
        // GEMS reactive gases (GRG) 
        GEMS_NO2 = 181,
        GEMS_SO2 = 182,
        GEMS_CO = 183,
        GEMS_FOR = 184,  // For (?)
        GEMS_O3 = 185,
        GHG_CO2 = 186, // GHG (?) 
        HORIZONTAL_LINE_OF_SIGHT_WIND_COMPONENT = 187,
        GHG_CH4 = 188,
        GHG_N2O = 189,

        /// Real part of TB L-band.
        TB_L_BAND_REAL = 190,

        /// Imaginary part of TB L-band.
        TB_L_BAND_IMAGINARY = 191,

        RADAR_REFLECTIVITY = 192,
        RADAR_DOPPLER_WIND = 195,
        AUX_VARIABLE = 200,
        PHASE_OF_AIRCRAFT_FLIGHT = 201, // FROM BUFR-CODE 008004/BOM 
        RADAR_RAIN_RATE = 202,
        RADAR_RAIN_RATE_2 = 203,
        OZONE_LAYER = 206,
        HEIGHT_ASSIGNMENT_METHOD = 211, // FROM BUFR-CODE 002231/BOM 
        SSMI_1D_VAR_MULTILEVEL_PSEUDO_VARIABLE = 215,
    };

    /// Returns the column name.
    static const char* columnName() { return "varno"; }
};

} // namespace cope

#endif // cope_columns_VarNo_H
