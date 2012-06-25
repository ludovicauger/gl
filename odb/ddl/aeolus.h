//
// Table Definition: aeolus tables
//
#ifdef ECMA

CREATE TABLE aeolus_hdr AS (
  aeolus_hdrflag aeolus_hdrflag_t,      // Aeolus header flags

  aeolus_1b     @LINK,  
  aeolus_auxmet @LINK,  
  aeolus_2b     @LINK,  

  productname[8] string,                // productname of originating L1B data
  geoid_seprtn  pk9real,

  mie_gwdhls    pk9real,
  mie_gwdhlswt  pk9real,
  ray_gwdhls    pk9real,
  ray_gwdhlswt  pk9real,

  laser_wavlen  pk9real,
  mie_errquant[3]  pk9real,
  ray_errquant[4]  pk9real,
  tripod_corrn[16] pk9real,

  mie_calib_valid  pk1int,

  mie_msmnsens  pk9real,
  mie_mszrfreq  pk9real,
  mie_msrspesd  pk9real,
  mie_rpmnsens  pk9real,

  ray_calib_valid  pk1int,

  ray_msmnsens  pk9real,
  ray_mszrfreq  pk9real,
  ray_msrspesd  pk9real,
  ray_rpmnsens  pk9real,

  aeolus_hdr_cal @LINK,

  dem_int_lat   pk9real,
  dem_int_lon   pk9real,
  dem_int_alt   pk9real,
);

CREATE TABLE aeolus_hdr_cal AS (
  calib_stepno                  pk1int,

  mie_frequency_offset          pk9real,
  mie_meas_response             pk9real,
  mie_meas_response_err         pk9real,
  mie_ref_pulse_response        pk9real,
  mie_ref_pulse_response_err    pk9real,

  ray_frequency_offset          pk9real,
  ray_meas_response             pk9real,
  ray_meas_response_err         pk9real,
  ray_ref_pulse_response        pk9real,
  ray_ref_pulse_response_err    pk9real,
);

CREATE TABLE aeolus_1b AS (
  azimuth              pk9real,         // BEAM AZIMUTH ANGLE
  channel              pk1int,          // Flag for Mie or Rayleigh
  aeolus_bin1b         pk1int,          // 1B bin number
  aeolus_meas          pk1int,          // measurement number
  lat                  pk9real,         // Latitude of measurement bin
  lon                  pk9real,         // Longitude of measurement bin
  altitude             pk9real,         // Altitude of measurement bin

  aocs_los_veloc       pk9real,
  scat_ratio           pk9real,

  mie_ref_pulse[$NUMAEOLUSSPECTROM]    pk9real,
  raya_refpulse                        pk9real,
  rayb_refpulse                        pk9real,
  mie_meas_data[$NUMAEOLUSSPECTROM]    pk9real,

  mie_usefulsig        pk9real,
  raya_usefulsig       pk9real,
  rayb_usefulsig       pk9real,

  msbininvalid pk1int,
  mie_snr      pk9real,
  raya_snr     pk9real,
  rayb_snr     pk9real,
);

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

#endif /* ECMA */
