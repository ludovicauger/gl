//
// Table Definition: aeolus tables
//

// aeolus header table, things that don't change at measurement level
CREATE TABLE aeolus_hdr AS (
  aeolus_hdrflag aeolus_hdrflag_t,      // Aeolus header flags

  aeolus_1b     @LINK,  
  aeolus_auxmet @LINK,  
  aeolus_2b     @LINK,  

  productname[8] string,                // productname of originating L1B data
  geoid_seprtn  pk9real,                // height of geoid above WGS84 ellipsoid

  mie_gwdhls    pk9real,                // Mie ground wind detection horizontal LOS wind
  mie_gwdhlswt  pk9real,                // Mie ground wind detection horizontal LOS weight
  ray_gwdhls    pk9real,                // Rayleigh ground wind detection horizontal LOS wind
  ray_gwdhlswt  pk9real,                // Rayleigh ground wind detection horizontal LOS weight

  laser_wavlen  pk9real,                // wavelength of laser
  mie_errquant[3]  pk9real,             // L1B Mie error coefficients
  ray_errquant[4]  pk9real,             // L1B Rayleigh error coefficients
  tripod_corrn[16] pk9real,             // tripod correction coefficients

  mie_calib_valid  pk1int,              // Mie calibration valid flag

  mie_msmnsens  pk9real,                // Mie measurement mean sensitivity
  mie_mszrfreq  pk9real,                // Mie measurement zero frequency
  mie_msrspesd  pk9real,                // Mie measurement response error standard deviation
  mie_rpmnsens  pk9real,                // Mie reference pulse mean sensitivity

  ray_calib_valid  pk1int,             // Rayleigh calibration valid

  ray_msmnsens  pk9real,        // Rayleigh measurement mean sensitivity
  ray_mszrfreq  pk9real,        // Rayleigh measurement zero frequency
  ray_msrspesd  pk9real,        // Rayleigh measurement response error standard deviation
  ray_rpmnsens  pk9real,        // Rayleigh reference pulse mean sensitivity

  aeolus_hdr_cal @LINK,

  dem_int_lat   pk9real,        // Latitude of the intersection of the DEM and line-of-sight
  dem_int_lon   pk9real,        // Longitude of the intersection of the DEM and line-of-sight
  dem_int_alt   pk9real,        // Altitude relative to the geoid of the intersection of the DEM and LOS
);

// aeolus header for calibration, non-linear calibration
CREATE TABLE aeolus_hdr_cal AS (
  calib_stepno                  pk1int,         // calibration step number

  mie_frequency_offset          pk9real,        // Mie frequency offset
  mie_meas_response             pk9real,        // Mie measurement response
  mie_meas_response_err         pk9real,        // Mie measurement response error
  mie_ref_pulse_response        pk9real,        // Mie reference pulse response
  mie_ref_pulse_response_err    pk9real,        // Mie reference pulse response error

  ray_frequency_offset          pk9real,        // Rayleigh frequency offset
  ray_meas_response             pk9real,        // Rayleigh measurement response
  ray_meas_response_err         pk9real,        // Rayleigh measurement response error
  ray_ref_pulse_response        pk9real,        // Rayleigh reference pulse response
  ray_ref_pulse_response_err    pk9real,        // Rayleigh reference pulse response error
);

// table for input Level 1B data
CREATE TABLE aeolus_1b AS (
  azimuth              pk9real,         // BEAM AZIMUTH ANGLE
  channel              pk1int,          // Flag for Mie or Rayleigh
  aeolus_bin1b         pk1int,          // 1B bin number
  aeolus_meas          pk1int,          // measurement number
  lat                  pk9real,         // Latitude of measurement bin
  lon                  pk9real,         // Longitude of measurement bin
  altitude             pk9real,         // Altitude of measurement bin

  aocs_los_veloc       pk9real,     // Attitude and orbit control sub-system line-of-sight velocity
  scat_ratio           pk9real,     // scattering ratio

  mie_ref_pulse[$NUMAEOLUSSPECTROM]    pk9real,  // Mie ACCD read-out for the reference pulses
  raya_refpulse                        pk9real,  // Rayleigh channel A read-out for the reference pulses
  rayb_refpulse                        pk9real,  // Rayleigh channel B read-out for the reference pulses
  mie_meas_data[$NUMAEOLUSSPECTROM]    pk9real,  // Mie ACCD read-out for the measurement channel

  mie_usefulsig        pk9real,      // Mie useful signal
  raya_usefulsig       pk9real,      // Rayleigh channel A useful signal
  rayb_usefulsig       pk9real,      // Rayleigh channel B useful signal

  msbininvalid pk1int,
  mie_snr      pk9real,               // Mie channel signal-to-noise ratio
  raya_snr     pk9real,               // Rayleigh channel A signal-to-noise ratio
  rayb_snr     pk9real,               // Rayleigh channel B signal-to-noise ratio
);

// table for auxiliary meteorological data
CREATE TABLE aeolus_auxmet AS (
  lat           pk9real,              // Latitude
  lon           pk9real,              // Longitude
  lev           pk9real,              // Model level (zero for surface values)
  ptop          pk9real,              // Pressure at top of layer
  pnom          pk9real,              // Nominal pressure within layer
  ztop          pk9real,              // Geopotential height at top of layer
  znom          pk9real,              // Nominal geopotential height within layer
  u             pk9real,              // Uwind
  v             pk9real,              // Vwind
  t             pk9real,              // Temperature
  rh            pk9real,              // Relative humidity
  q             pk9real,              // Specific humidity
  cc            pk9real,              // Cloud cover
  clwc          pk9real,              // Cloud liquid water content
  ciwc          pk9real,              // Cloud ice water content
  error_t       pk9real,              // Error estimate for temperature
  error_rh      pk9real,              // Error estimate for relative humidity
  error_p       pk9real,              // Error estimate for pressure
);

//table for Level 2B product
CREATE TABLE aeolus_2b AS (
  azimuth pk9real,                      // BEAM AZIMUTH ANGLE
  channel              pk1int,          // Flag for Mie or Rayleigh
  bin2b                pk1int,          // 2B bin number
  hlos_method          pk1int,          // HLOS method
  cog_lat              pk9real,         // COG latitude
  cog_lon              pk9real,         // COG longitude
  cog_zbase            pk9real,         // COG height of layer base
  cog_ztop             pk9real,         // COG height of layer top
  hlos                 pk9real,         // HLOS in observation bin
  hlos_err             pk9real,         // HLOS err estimate
);

