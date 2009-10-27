//
//  Data layout (schema) for CY30R2 : 
//
//  ECMASCR & ECMA table hierarchy:
//
//      1  desc
//      2  +---> ddrs
//      3  +---> poolmask
//      4  +---> timeslot_index
//      5  |     +---> index
//      6  |     |     +---> hdr
//      7  |     |     |     +---> sat
//      8  |     |     |     |     +---> reo3
//      9  |     |     |     |     |     +---> reo3_body
//     10  v     v     v     v     +---> satob
//     11  |     |     |     |     +---> scatt
//     12  |     |     |     |     |     +---> scatt_body
//     13  |     |     |     |     +---> ssmi
//     14  |     |     |     |     |     +---> ssmi_body
//     15  |     |     |     |     +---> atovs
//     16  |     |     |     |     |     +---> atovs_pred
//     17  |     |     |     |     |     +---> atovs_body
//     18  |     |     |     |     +---> limb
//     18a |     |     |     |     +---> aeolus_hdr
//     18b |     |     |     |     !     +---> aeolus_hdr_cal
//     18c |     |     |     |     |     +---> aeolus_1b
//     18d |     |     |     |     |     +---> aeolus_auxmet
//     18e |     |     |     |     |     +---> aeolus_2b
//     19  |     |     |     |     +---> radar_station
//     20  |     |     |     |     +---> radar            
//     21  |     |     |     |     |     +---> radar_body 
//     22  |     |     |     +---> bufr
//     23  |     |     |     +---> body
//     24  |     |     |     +---> errstat
//     25  |     |     |     +---> update_1
//     26  |     |     |     +---> update_2
//     27  |     |     |     +---> update_3
//
//  CCMA table hierarchy:
//
//
//      1  desc
//      2  +---> ddrs
//      3  +---> poolmask
//      4  +---> timeslot_index
//      5  |     +---> index
//      6  |     |     +---> hdr
//      7  |     |     |     +---> sat
//      8  |     |     |     |     +---> reo3
//      9  |     |     |     |     |     +---> reo3_body
//     10  |     |     |     |     +---> satob
//     11  v     v     v     v     +---> atovs
//     12  |     |     |     |     |     +---> atovs_pred
//     13  |     |     |     |     |     +---> atovs_body
//     14  |     |     |     |     +---> limb
//     15  |     |     |     |     +---> radar_station
//     16  |     |     |     |     +---> radar            
//     17  |     |     |     |     |     +---> radar_body 
//     18  |     |     |     +---> body
//     19  |     |     |     +---> errstat
//     20  |     |     |     +---> update_1
//     21  |     |     |     +---> update_2
//     22  |     |     |     +---> update_3
//
// Variables
//

SET  $NMXUPD = 3; // Maximum number of updates supported with this layout (min = 1 & max = 10)

SET  $NUMAUX = 9; // No. of auxiliary obsvalue's per body; aux1 ==> aux[$NUMAUX]
SET  $NUMTHBOX = 3; // No. of thinning boxes (see also ifs/module/yomdb.F90)
SET  $NUMEV = 1;  // Maximum number of retained eigenvectors of obs. err. corr. matrix
SET  $NUMAEOLUSCALIBSTEPS = 60; // No. of Aeolus calibration steps, ideally 60.
SET  $NUMAEOLUSSPECTROM   = 20; // No. of Aeolus spectrometer lines, was 18, now 20.

SET  $NUMRAINTBDIAG = 16; // No. of diagnostic output variables for cloud/rain assimilation, 
                          // see JP_NMWAVE_DIAG in IFS/MODULE/YOMDB.F90

// Aligned tables (contain the same no. of rows when requested over the @LINK)
RESET ALIGN;
ALIGN(body,errstat,update[1:$NMXUPD],atovs_body,scatt_body,ssmi_body,radar_body,reo3_body);
ALIGN(atovs,atovs_pred);

// @LINKs with maximum jump of one ("one-loopers")
// Rows in these tables have one-to-one correspondence over the @LINK
RESET ONELOOPER;
ONELOOPER(index,hdr);
ONELOOPER(hdr,sat);
ONELOOPER(sat,atovs,ssmi,scatt,satob,reo3,limb,radar,radar_station);

// Define shared links (new option; not available through command line)
// (these aren't working properly ... yet (as of 29/8/2001 SS)
//SHAREDLINK(body,errstat,update[1:$NMXUPD]);

#include "mdi.h"
#include "obstype.h"
#include "varno.h"
#include "vertco_type.h"
#include "ppcode.h"
#include "sensor.h"

SET  $BG = 1;
SET  $ADJ = 2;

//
// Type definitions
//

//CREATE TYPE obschar_t AS (
//  codetype bit10,                       // OBS. CODE TYPE 
//  instype bit10,                        // INS. TYPE 
//  retrtype bit6,                        // RETRIEVAL TYPE 
//  datagroup bit6,                       // DATA PROCESSING GROUP
//);

CREATE TYPE report_rdbflag_t AS (
  lat_humon bit1,  
  lat_QCsub bit1,  
  lat_override bit1,  
  lat_flag bit2,  
  lat_HQC_flag bit1,  
  lon_humon bit1,  
  lon_QCsub bit1,  
  lon_override bit1,  
  lon_flag bit2,  
  lon_HQC_flag bit1,  
  date_humon bit1,  
  date_QCsub bit1,  
  date_override bit1,  
  date_flag bit2,  
  date_HQC_flag bit1,  
  time_humon bit1,  
  time_QCsub bit1,  
  time_override bit1,  
  time_flag bit2,  
  time_HQC_flag bit1,  
  stalt_humon bit1,  
  stalt_QCsub bit1,  
  stalt_override bit1,  
  stalt_flag bit2,  
  stalt_HQC_flag bit1,  
);

CREATE TYPE status_t AS (
  active bit1,                          // ACTIVE FLAG
  passive bit1,                         // PASSIVE FLAG
  rejected bit1,                        // REJECTED FLAG
  blacklisted bit1,                     // BLACKLISTED
#ifdef ECMA
  // BLACKLIST FAILCODE BITS
  monthly bit1,
  constant bit1,
  experimental bit1,
  whitelist bit1,
#endif //* ECMA *//
);

CREATE TYPE instrm_t = pk1int;

CREATE TYPE datum_rdbflag_t AS (
  press_humon bit1,  
  press_QCsub bit1,  
  press_override bit1,  
  press_flag bit2,  
  press_HQC_flag bit1,  
  press_judged_prev_an bit2,  
  press_used_prev_an bit1,  
  _press_unused_6 bit6,  
  varno_humon bit1,  
  varno_QCsub bit1,  
  varno_override bit1,  
  varno_flag bit2,  
  varno_HQC_flag bit1,  
  varno_judged_prev_an bit2,  
  varno_used_prev_an bit1,  
//  _varno_unused_6 bit6,  
);

CREATE TYPE datum_flag_t AS (
  final bit4,                           // FINAL FLAG
  fg bit4,                              // FIRST GUESS FLAG
  depar bit4,                           // DEPARTURE FLAG
  varQC bit4,                           // VARIATIONAL QUALITY FLAG
  blacklist bit4,                       // BLACKLIST FLAG
  ups bit1,                             // d'utilisation par analyse de pression de surface
  uvt bit1,                             // d'utilisation par analyse de vent et temperature
  uhu bit1,                             // d'utilisation par analyse d'humidite
  ut2 bit1,                             // d'utilisation par analyse de temperat ure a 2m
  uh2 bit1,                             // d'utilisation par analyse d'humidite a 2m
  uv1 bit1,                             // d'utilisation par analyse de vent a 10m
  urr bit1,                             // d'utilisation par analyse de precipitations
  usn bit1,                             // d'utilisation par analyse de neige
  usst bit1,                            // d'utilisation par analyse de temperature de surface de la mer
);

#ifdef ECMA
CREATE TYPE level_t AS (
  //id bit9,                              // PILOT LEV. ID.
  maxwind bit1,                         // MAX WIND LEVEL
  tropopause bit1,                      // TROPOPAUSE 
  D_part bit1,                          // D PART
  C_part bit1,                          // C PART
  B_part bit1,                          // B PART
  A_part bit1,                          // A PART
  surface bit1,                         // SURFACE LEVEL
  signwind bit1,                        // SIGNIFICANT WIND LEVEL
  signtemp bit1,                        // SIGNIFICANT TEMPR. LEVEL
);
#endif //* ECMA *//

CREATE TYPE report_event1_t AS (
  no_data bit1,  
  all_rejected bit1,  
  bad_practice bit1,  
  rdb_rejected bit1,  
  rdb_activated bit1,  
  whitelist_activated bit1,  
  horipos_outrange bit1,  
  vertpos_outrange bit1,  
  time_outrange bit1,  
  redundant bit1,  
  land bit1,  
  sea bit1,  
  stalt_missing bit1,  
  modsurf_stalt_distance bit1,  
  namelist_rejected bit1,  
  QC_failed bit1,  
);

#ifdef ECMA
CREATE TYPE report_event2_t = pk1int;

CREATE TYPE report_blacklist_t AS (
  obstype bit1,  
  statid bit1,  
  codetype bit1,  
  instype bit1,  
  date bit1,  
  time bit1,  
  lat bit1,  
  lon bit1,  
  stalt bit1,
  scanpos bit1,  
  retrtype bit1,  
  QI_1 bit1,  
  QI_2 bit1,  
  QI_3 bit1,  
  sea_ice bit1,  
  modoro bit1,  
  lsmask bit1,  
  rlsmask bit1,  
  modPS bit1,  
  modTS bit1,  
  modT2M bit1,  
  modtop bit1,
  sensor bit1,
  fov bit1,
  satza bit1,
  andate bit1,
  antime bit1,
);
#endif //* ECMA *//

CREATE TYPE datum_event1_t AS (
  vertco_missing bit1,  
  obsvalue_missing bit1,  
  fg_missing bit1,  
  rdb_rejected bit1,  
  rdb_activated bit1,  
  whitelist_activated bit1,  
  bad_practice bit1,  
  vertpos_outrange bit1,  
  reflevel_outrange bit1,  
  fg2big bit1,  
  depar2big bit1,  
  obs_error2big bit1,  
  datum_redundant bit1,  
  level_redundant bit1,  
  land bit1,  
  sea bit1,  
  not_analysis_varno bit1,  
  duplicate bit1,  
  levels2many bit1,  
  multilevel_check bit1,  
  level_selection bit1,  
  vertco_consistency bit1,  
  vertco_type_changed bit1,  
  namelist_rejected bit1,  
  combined_flagging bit1,  
  report_rejected bit1,  
  varQC_performed bit1,
  obserror_increased bit1,
  contam_cld_flag bit1,
  contam_rain_flag bit1,
);

#ifdef ECMA
CREATE TYPE datum_event2_t = pk1int;

CREATE TYPE datum_blacklist_t AS (
  varno bit1,  
  vertco_type bit1,  
  press bit1,  
  press_rl bit1,  
  ppcode bit1,
  obsvalue bit1,  
  fg_depar bit1,  
  obs_error bit1,  
  fg_error bit1,  
  winchan_dep bit1,
  obs_t bit1,
);
#endif //* ECMA *//

CREATE TYPE varno_presence_t AS (
                      // presence of (any) ...
  other bit1,         //   bit#0 for non-categorized variable no.
  ps bit1,            //   1  : surface pressure
  wind bit1,          //   2  : wind-components
  t bit1,             //   3  : temperature
  z bit1,             //   4  : geopotential
  rh bit1,            //   5  : relative humidity
  q bit1,             //   6  : specific humidity
  obs2m bit1,         //   7  : 2m observations
  snow bit1,          //   8  : snow obs.
  rain bit1,          //   9  : rain (liquid/solid)
  rawbt bit1,         //   10 : brightness temperature
  rawra bit1,         //   11 : raw radiance
  ozone bit1,         //   12 : ozone
  dz bit1,            //   13 : thickness
  pwc bit1,           //   14 : pwc
  time_period bit1,   //   15 : time period (of rain etc.)
);

CREATE TYPE aeolus_hdrflag_t AS ( 
  nadir_location    bit1, //  bit#0 = 1 for location at nadir (calibration mode)
  orbit_predicted   bit1, //      1         location from orbit predictor
  omit_from_EE      bit1, //      2         predicted location to omit from EE product
);

//
// Table definitions (now in a more logical order)
//

CREATE TABLE desc AS (
  expver string,
  andate YYYYMMDD,  
  antime HHMMSS,  

  // creation date, time and created by whom (username)
  creadate YYYYMMDD,
  creatime HHMMSS,
  creaby   string,

  // modification date, time and modified by whom (username)
  moddate YYYYMMDD,
  modtime HHMMSS,
  modby   string,

  // max. no. of updates for this database (= $MXUP_TRAJ)
  mxup_traj pk1int,

  ddrs @LINK,  
  poolmask @LINK,
  timeslot_index @LINK,  

  latlon_rad pk1int, // ==1 if (lat,lon) is in radians, ==0 if in degrees 

  // Ensemble Data Assimilation (enda)-setup
  enda_member     pk1int, // enda-member number : 0=control, >0 member#
);

CREATE TABLE ddrs AS (
  ddrno pk1int,  
  wordno pk1int,  
  bulkdata pk9real,  
);

CREATE TABLE poolmask AS (
  tslot pk1int,
  obstype pk1int,
  codetype pk1int,
  sensor pk1int,
  bufrtype pk1int,
  subtype pk1int,
  satinst pk1int,
  poolno pk1int,
  hdr_count pk1int,
  body_count pk1int,
  max_bodylen pk1int,
);

CREATE TABLE timeslot_index AS ( // More direct access to time slot data
  timeslot pk1int,
  index @LINK,
);

CREATE TABLE index AS (
  target pk1int,  // Target pool number for CCMA
  procid pk1int,  // normally the same as pool number (in ECMA)
  tslot pk1int,  
  kset pk1int,  
  abnob pk1int,  
  mapomm pk1int,  
  hdr @LINK,  
);

CREATE TABLE hdr AS (
  seqno pk1int,                         // OBSERVATION SEQUENCE
  subseqno pk1int,                      // OBSERVATION SEQUENCE for SUB-WINDOWS
  obstype pk1int,                       // OBSERVATION TYPE
//  obschar OBSCHAR_t,                  // OBSERVATION CHARACTERISTICS
  codetype pk1int,                      // OBSERVATION CODE TYPE
  insttype pk1int,                      // OBSERVATION INSTRUMENT TYPE
  retrtype pk1int,                      // OBSERVATION RETRIEVAL TYPE
  areatype pk1int,                      // OBSERVATION AREA TYPE
  zone pk9int,                          // Used by Meteo France
  date YYYYMMDD,                        // OBS. DATE
  time HHMMSS,                          // OBS. EXACT TIME
  enda_count pk1int,                    // Number of enda-members active for this hdr-entry
  status STATUS_t,                      // REPORT'S STATUS
  event1 REPORT_EVENT1_t,               // REPORT'S EVENTS (PART 1)
  sortbox pk1int,                       // SORTING BOX
  sitedep pk1int,                       // site dependent
  source string,                        // Source ID of obs. (CHARACTER*8) : Re-analysis purposes
  statid string,                        // STATION ID (CHARACTER*8)
  ident pk1int,                         // Integer equivalent of STATION ID (or zero)
  lat pk9real,                          // LATITUDE
  lon pk9real,                          // LONGITUDE
  country_code pk1int,                  // Observation's (dialing) country code (i.e. 44=U.K., 33=France, 358=Finland etc.)
  stalt pk9real,                        // ALTITUDE
  sea_ice pk9real,                       // MODEL'S SEA ICE FRACTION
  modoro pk9real,                       // MODEL'S OROGRAPHY
  modlsm pk9real,                       // MODEL'S LAND/SEA MASK
  trlat pk9real,                        // TRANSFORMED LAT.
  trlon pk9real,                        // TRANSFORMED LON.
  instspec INSTRM_t,                    // INST. SPEC. WORD POSITIONS
  anemoht pk9real,                      // HEIGHT OF ANEMOMETER
  baroht pk9real,                       // HEIGHT OF BAROMETRE
  tbflag pk1int,                        // BRIGHTNESS TEMP FLAG - MWAVE
  tbdiag[$NUMRAINTBDIAG] pk9real,       // TB-diagnostix - MWAVE
  tbgnorm pk9real,                      // TB gradient-norm diagnostix - MWAVE
  tbcloud pk1int,                       // Cloud and rain determined from TB - MWAVE
  tb_dist pk9real,                      // DIST TO NEAREST GP - MWAVE
  ifovnumb pk1int,                      // FOV
  sat_zenith pk9real,                   // SATELLITE INSTRUMENT ZENITH ANGLE (pb 12/03/2008)
  sat_azimuth pk9real,                  // SATELLITE INSTRUMENT AZIMUTH ANGLE (pb 12/03/2008)
  sun_zenith pk9real,                   // SOLAR ZENITH ANGLE (pb 12/03/2008)
  sun_azimuth pk9real,                  // SOLAR AZIMUTH ANGLE (pb 12/03/2008)
  radcurv pk9real,                      // RADIUS OF CURVATURE (sbh 30/09/2003)
  limb_azimuth pk9real,                 // AZIMUTHAL ANGLE OF LIMB (sbh 19/05/2004)
  undulation pk9real,                   // UNDULATION AT OBS LOCATION (sbh 24/01/2006) 
  sensor pk1int,                        // SATELLITE SENSOR INDICATOR
  numlev pk1int,                        // No. of distinct pressure levels in bodies
  numactiveb pk1int,                    // No. of active body entries (i.e. status.active@body == 1)
  checksum pk9real,                     // A check sum of obsvalues where press & obsvalue is not NULL
  varno_presence varno_presence_t,      // Variable presence flag
  sat @LINK,  
  body @LINK,  
  errstat @LINK,  
  update[1:$NMXUPD] @LINK,  
  rdbflag REPORT_RDBFLAG_t,             // REPORT'S FLAGS
  subtype pk1int,                       // BUFR subtype for reference
  bufrtype pk1int,                      // BUFR-type
  satinst pk1int,                       // Satellite sensor/instrument in BUFR/WMO-world
  satname[4] string,                    // Satellite name (4 words, up to 32 bytes; see suobarea.F90)
  retrsource pk1int,                    // SOURCE/ORIGINATOR OF RETRIEVED ATMOSPHERIC CONSTITUENT
#ifdef ECMA
  thinningkey[$NUMTHBOX] pk9real,       // Thinning key
  thinningtimekey pk9real,              // Thinning time key
  blacklist REPORT_BLACKLIST_t,         // REPORT'S BLACKLIST EVENTS
  event2 REPORT_EVENT2_t,               // REPORT EVENTS (PART 2) WORD POS.
  bufr @LINK,                           // Link to BUFR-data
  subsetno pk9int,                      // Multisubset number in BUFR-msg (=0 for single subset)
  station_type pk1int,                  // SYNOP/SHIPs (needed to find out if DRIBU)
  sonde_type pk1int,                    // In order to do bias corr. of TEMPs
  satem_instdata pk1int,                // INS. DATA USED IN PROC. for old-SATEM
  satem_dataproc pk1int,                // DATA PROC. TECHNIQUE USED for old-SATEM
#endif //* ECMA *//
);

#ifdef ECMA
CREATE TABLE bufr AS (
  msg bufr, // Just a set of 4-byte sequences after each other
);
#endif //* ECMA *//

CREATE TABLE sat AS (
  satid pk1int,                        // Integer equivalent to statid@hdr or 0; same as ident@hdr
  atovs @LINK,  
  reo3  @LINK,  
  satob @LINK,  
  limb  @LINK,
  ssmi @LINK,
#ifdef ECMA
  scatt @LINK,
  aeolus_hdr @LINK,  
#endif //* ECMA *//
  radar_station @LINK,
  radar @LINK,
  gen_centre pk1int,
  gen_subcentre pk1int,
  datastream pk1int,
);

-- The following depends on reo3 data, so watch for it!
SET $mx_ak = 50;                        // depends on jpmx_ak in module/parcma and bufr2odb_gch2.F90  and  varindex_module.F90!!
CREATE TABLE reo3 AS (
  instrument_type pk1int,               // SATELLITE INSTRUMENT
  product_type pk1int,                  // PRODUCT TYPE FOR RETRIEVED ATMOSPHERIC GASES
  lat_fovcorner[1:4] pk9real,           // LATITUDE FIELD OF VIEW CORNER 1-4
  lon_fovcorner[1:4] pk9real,           // LONGITUDE FIELD OF VIEW CORNER 1-4
  solar_elevation pk9real,              // SOLAR ELEVATION
  fov pk1int,                           // FIELD OF VIEW NUMBER
  cloud_cover pk9real,                  // CLOUD COVER
  cloud_top_press pk9real,              // PRESSURE AT TOP OF CLOUD
  quality_retrieval pk1int,             // QUALITY OF RETRIEVAL
  number_layers pk1int,                 // NUMBER OF RETRIEVED LAYERS
  reo3_body @LINK,
  solar_zenith pk9real,                 // SOLAR ZENITH ANGLE 
  solar_azimuth pk9real,                // SOLAR AZIMUTH ANGLE 
  satellite_zenith pk9real,             // SATELLITE ZENITH ANGLE 
  satellite_azimuth pk9real,            // SATELLITE AZIMUTH ANGLE 
  snow_ice_indicator pk1int,            // SNOW/ICE INDICATOR 
  surface_type_indicator pk1int,        // SURFACE TYPE 
  methane_correction pk9real,           // SCIAMACHY METHANE CORRECTION FACTOR
  surface_height pk9real,               // SURFACE HEIGHT
);

CREATE TABLE reo3_body AS (
  nak pk1int,                           // number of averaging kernel elements
  wak[$mx_ak] pk9real,                 // averaging kernel weights
  pak[$mx_ak] pk9real,                 // averaging kernel pressures
  apak[$mx_ak] pk9real,                 // averaging kernel prior profile
);

-- The following depends on RTTOV, so watch for it!
SET $mx_satob_weight = 43;

CREATE TABLE satob AS (
  comp_method pk1int,                   // CLOUD MOTION COMP. METHOD
  instdata pk1int,                      // INS. DATA USED IN PROC.
  dataproc pk1int,                      // DATA PROC. TECHNIQUE USED
  QI[3] pk1int,                         // Quality indicators
  ht_assgn_mthd pk1int,                 // 002231 HEIGHT ASSIGNMENT METHOD
  segment_size_x pk9real,               // RESOLUTION, x-direction
  segment_size_y pk9real,               // RESOLUTION, y-direction
  chan_freq pk9real,                    // Satellite Channel Centre Frequency [Hz] (02197) for subtype=87 only
  tb pk9real,                           // Coldest cluster temperature
  t pk9real,                            // Temperature at SATOB p
  zenith pk9real,                       // Satellite zenith angle
  shear pk9real,                        // Diff. in speed 50hPa above/below
  t200 pk9real,                         // 200 hPa temperature
  t500 pk9real,                         // 500 hPa temperature
  top_mean_t pk9real,                   // Mean temperature between 80 hPa & p
  top_wv pk9real,                       // Integrated WV above p
  dt_by_dp pk9real,                     // Diff in temp. 50hPa above/below
  p_best pk9real,                       // "Best fit" pressure
  u_best pk9real,                       // U at "best fit" pressure
  v_best pk9real,                       // V at "best fit" pressuree
  dd_best pk9real,                      // wind direction at "best fit" pressure
  ff_best pk9real,                      // wind speed at "best fit" pressure
  p_old pk9real,                        // Originally assigned pressure
  u_old pk9real,                        // U at old pressure
  v_old pk9real,                        // V at old pressure
  weight[$mx_satob_weight] pk9real,     // Weight for obs operator (note hardwiring - see jpmx_satob_weight in module parcma)
);

CREATE TABLE atovs AS (
#ifdef ECMA
  scanline pk1int,                      // SCAN LINE NUMBER                   
  fov pk1int,                           // FIELD OF VIEW NUMBER               
  cldptop[1:3] pk9real,                 // CLOUD TOP PRESS. FROM HIRS RADIANCES
  cldne[1:3] pk9real,                   // CLOUD EMISSIVITY FROM HIRS RADIANCES
  station_height pk9real,               // HEIGHT OF STATION         
  zenith pk9real,                       // SATELLITE ZENITH ANGLE 
  bearing_azimuth pk9real,              // BEARING OR AZIMUTH
  solar_zenith pk9real,                 // SOLAR ZENITH ANGLE
  solar_azimuth pk9real,                // SOLAR AZIMUTH
  cldcover pk1int,                      // CLOUD PERCENTAGE FROM VISNIR FOR AIRS
  vertsign[3:4] pk1int,  
  landsea pk1int,                       // LAND/SEA QUALIFIER
  landsurf_height pk9real,              // HEIGHT OF LAND SURFACE
  scanline_status pk1int,               // scanline status
  water_fraction  pk9real,              // water fraction
  land_type       pk1int,               // main land type
  land_fraction   pk9real,              // main type type fraction
  skintemp pk9real,                     // SKIN TEMPERATURE
  press[2:2] pk9real,  
  iterno_1dvar pk1int,                  // 1D VAR ITERATION NUMBER
  error_1dvar pk1int,                   // 1D VAR ERROR(S)
  channel_1dvar[0:1] pk1int,  
  presat_flags pk1int,                  // PRESAT SUMMARY FLAGS
  iterno_conv_1dvar pk1int,             // 1D VAR NO. OF ITER. FOR CONVERGENCE
  failure_1dvar pk1int,                 // 1D VAR FAILURE INDICATOR
  landsea_obs pk1int,                   //  land/sea surface from obs report
  provider_qc pk1int,                   //  QC as determined by data provider
  clw pk9real,                          // model integrated cloud liquid water (kg/m**2)
  ciw pk9real,                          // model integrated cloud ice water (kg/m**2)
  avhrr_mean_vis pk9real,               //  Mean AVHRR Ch 1 radiances in FOV
  avhrr_stddev_vis pk9real,             //  Std. Dev. of AVHRR Ch 1 radiances in FOV
  avhrr_mean_ir pk9real,                //  Mean AVHRR Ch 5 radiances in FOV
  avhrr_stddev_ir pk9real,              //  Std. Dev. of AVHRR Ch 5 radiances in FOV
  avhrr_max_cluster pk9real,            //  Fractional size of maximum AVHRR Cluster (IASI)
  avhrr_coldest_cluster_ir pk9real,     //  Mean AVHRR Ch 5 radiances for coldest cluster
  avhrr_warmest_cluster_ir pk9real,     //  Mean AVHRR Ch 5 radiances for warmest cluster
  avhrr_largest_cluster_ir pk9real,     //  Mean AVHRR Ch 5 radiances for largest cluster
  avhrr_num_clusters pk9real,           //  Number of AVHRR clusters
#endif //* ECMA *//
#ifdef CCMA
  cldptop[1:3] pk9real,                 // CLOUD TOP PRESS. FROM HIRS RADIANCES
  cldne[1:3] pk9real,                   // CLOUD EMISSIVITY FROM HIRS RADIANCES
  scanline pk1int,                      // SCAN LINE NUMBER                   
  fov pk1int,                           // FIELD OF VIEW NUMBER               
  cldcover pk1int,                      // CLOUD PERCENTAGE FROM VISNIR FOR AIRS
  zenith pk9real,                       // SATELLITE ZENITH ANGLE 
  bearing_azimuth pk9real,              // BEARING OR AZIMUTH
  solar_zenith pk9real,                 // SOLAR ZENITH ANGLE
  solar_azimuth pk9real,                // SOLAR AZIMUTH
  provider_qc pk1int,                   //  QC as determined by data provider
  avhrr_mean_ir pk9real,                //  Mean AVHRR Ch 5 radiances in FOV
  avhrr_stddev_ir pk9real,              //  Std. Dev. of AVHRR Ch 5 radiances in FOV
  avhrr_num_clusters pk9real,           //  Number of AVHRR clusters FOV
#endif //* CCMA *//
  atovs_pred @LINK,  
  atovs_body @LINK, 
);

CREATE TABLE atovs_pred AS (
  predictor[16] pk9real,  
  skintemp[$NMXUPD] pk9real,            // SKIN TEMPERATURE, per NRESUPD
  co2bg_s pk9real,                      // Strat. CO2 BACKGROUND
  co2er_s pk9real,                      // Strat. CO2 BACKGROUND ERROR
  co2aner_s pk9real,                    // Strat. CO2 ANALYSIS ERROR
  co2inc_s pk9real,                     // Strat. CO2 INCREMENT
  co2_s[$NMXUPD] pk9real,               // Strat. CO2, per NRESUPD
  co2bg_t pk9real,                      // Trop. CO2 BACKGROUND
  co2er_t pk9real,                      // Trop. CO2 BACKGROUND ERROR
  co2aner_t pk9real,                    // Trop. CO2 ANALYSIS ERROR
  co2inc_t pk9real,                     // Trop. CO2 INCREMENT
  co2_t[$NMXUPD] pk9real,               // Trop. CO2, per NRESUPD
  tropo pk9real,                        // Tropopause level
  ctop[$NMXUPD] pk9real,               // CTOP       per NRESUPD
  camt[$NMXUPD] pk9real,               // Camt       per NRESUPD
  ctopbg pk9real,                       // CTOP BACKGROUND
  ctoper pk9real,                       // CTOP BACKGROUND ERROR
  ctopinc pk9real,                       // CTOP INCREMENT 
  camtbg pk9real,                       // CAMT BACKGROUND
  camter pk9real,                       // CAMT BACKGROUND ERROR
  camtinc pk9real,                       // CAMT INCREMENT 

);

#ifdef ECMA
CREATE TABLE scatt AS (
  cellno pk1int,                        // WAVE-VECTOR CELL NO.
  nretr_amb pk1int,                     // NUMBER OF RETRIEVED AMBIGUITIES
  prodflag pk1int,                      // ECMWF PRODUCT FLAG
  wvc_qf pk1int,                        // ORIGINAL WIND VECTOR CELL QUALITY FLAG
  scatt_body @LINK,  
);
#endif //* ECMA *//


CREATE TABLE ssmi AS (
  scanline pk1int,         // SCAN LINE NO.
  scanpos pk1int,          // POSITION NUMBER ALONG SCAN
  zenith pk9real,          // ZENITH ANGLE
  orbit pk1int,            // ORBIT NO.
  typesurf pk1int,         // TYPE OF SURFACE
#ifdef ECMA
  vertsign pk1int,         // VERTICAL SIGNIFICANCE
  azimuth pk9real,         // AZIMUTH ANGLE
  iterno_conv_1dvar pk1int,// NO. OF ITERATIONS 
  simno_conv_1dvar pk1int, // NO. OF SIMULATIONS 
  failure_1dvar pk1int,    // FAILURE INDICATOR
  epsg_1dvar pk9real, // 1D VAR CONVERGENCE CRITERION
  minim_status_1dvar pk1int,   // 1D VAR MINIMISATION STATUS
  surfpress[1] pk9real,    // from slev, SFC PRESSURE
  skintemp[1] pk9real,     // from slev, SKIN TEMPERATURE
  u10m[2] pk9real,         // from slev, U-WIND 10M
  v10m[2] pk9real,         // from slev, V-WIND 10M
  prec_st[2] pk9real,      // new      , SFC STRAT. PRECIP.
  prec_cv[2] pk9real,      // new      , SFC CONV. PRECIP.
  cost pk9real,            // Ratio of cost functions Jo/Jo_n
  sfc_rain_3d_fg pk9real,  // Rain at FG from 3D model
  sfc_snow_3d_fg pk9real,  // ditto snow
  sfc_rain_3d_an pk9real,  // Rain at 4D-Var analysis from 3D model
  sfc_snow_3d_an pk9real,  // ditto snow  
  rwp[4] pk9real,          // Rain, snow, cloud water and cloud ice paths [kg m^-2]
  swp[4] pk9real,
  cwp[4] pk9real,
  iwp[4] pk9real,  
  ssmi_body @LINK,  
#endif //* ECMA *//
);

CREATE TABLE radar_station AS (
  ident          pk1int,          // identificateur du radar
  type           string,          // type de radar
  lat            pk9real,         // latitude du radar
  lon            pk9real,         // longitude du radar
  stalt          pk9real,         // altitude du radar
  antenht        pk9real,         // hauteur de l'antenne
  beamwidth      pk9real,         // ouverture a 3dBz
  frequency      pk9real,         // frequence des impulsions
);

SET $mx_radar_niv = 15;
CREATE TABLE radar AS (
  iternoconv_1dv     pk1int,          // Nbre iterations du 1Dvar
  failure_1dv        pk1int,          // Indicateur d'erreurs du 1Dvar
  qmod[$mx_radar_niv]   pk9real,         // humidite sur niveaux modle
  zsimp[$mx_radar_niv]  pk9real,         // reflectivite simple          
  radar_body  @LINK, 
);

-- The following depends on rtlimb instruments (jpmxtan in mod_rtlimb_cparam),
-- so watch for it!
SET $mx_limb_tan = 17;

CREATE TABLE limb AS (
  ntan pk1int,                          // Number of sweeps
  ztan[$mx_limb_tan] pk9real,            // Tangent height
  ptan[$mx_limb_tan] pk9real,            // Tangent pressure
  thtan[$mx_limb_tan] pk9real,           // Along-orbit angle, relative to lat/long
#ifdef ECMA
  cloud_index[$mx_limb_tan] pk9real,     // Remedios & Spang cloud index
  window_rad[$mx_limb_tan] pk9real,      // Radiance in 960.7 cm-1 channel
#endif //* ECMA *//
);

CREATE TABLE body AS (
  varno pk1int,                         // VARIABLE NUMBER
  vertco_type pk1int,                   // VERTICAL COORDINATE TYPE
  anflag DATUM_FLAG_t,                  // OBSERVATION FLAGS
  enda_count pk1int,                    // Number of enda-members active for this body-entry
  // status STATUS_t,                      // OBSERVATION STATUS
  status TYPEOF(status@hdr),            // New feature; equivalent to old def : "status STATUS_t"
  event1 DATUM_EVENT1_t,                // OBSERVATION EVENTS (PART 1)
  entryno pk1int,                       // ENTRY SQ. NO. 
  press pk9real,                        // VERTICAL COORDINATE REFERENCE 1
  press_rl pk9real,                     // VERTICAL COORDINATE REFERENCE 2
  obsvalue pk9real,                     // OBSERVED VARIABLE
  tbvalue pk9real,                      // BRIGHTNESS TEMP
  tbvaluetl pk9real,                    // BRIGHTNESS TEMP
  tbvaluead pk9real,                    // BRIGHTNESS TEMP
  aux[$NUMAUX] pk9real,                 // Auxiliary obsvalues; 
                                        //   say aux[1:2] := (ff,dd) foreach u or v,
                                        //   or aux_1 i.e. aux[1] could be Td for T & vice versa
  varbc_ix pk1int,                      // VarBC group index
  biascorr pk9real,                     // RADIANCE BIAS CORRECTION
  biasctrl pk9real,                     // VARIATIONAL BIAS CORRECTION
  rdbflag DATUM_RDBFLAG_t,              // OBSERVATION FLAGS (RDB)
  tcwv_fg pk9real,                      // TCWV OBS -> MDB1BPWS
#ifdef ECMA
  blacklist DATUM_BLACKLIST_t,          // OBSERVATION BLACKLIST EVENTS
  event2 DATUM_EVENT2_t,                // DATUM EVENTS (PART 2) WORD POS.
  ppcode pk1int,                        // PRESSURE CODE
  level LEVEL_t,                        // PILOT LEVEL ID.
#endif //* ECMA *//
  an_depar pk9real,                     // OBSERVED MINUS ANALYSED VALUE
  fg_depar pk9real,                     // OBSERVED MINUS FIRST GUESS VALUE
  fg_check[2] pk9real,  
  fc_sens_obs pk9real,                  // forecast sensitivity to the observations
  an_sens_obs pk9real,                  // analysis sensitivity to the obs
// The following 4 entries will be moved into @atovs_body-table, when it becomes available
  cld_fg_depar pk9real,                 //  FG departure for cloudy radiances
  surfemiss pk9real,                    //  surface emissivity
  csr_pclear pk9real,                   //  percentage of clear pixels in mean CSR
  csr_pcloudy pk9real,                  //  percentage of cloudy pixels in mean CSR

  rank_cld pk9real,                     // channel ranking for cloud detection
  rank_an pk9real,                      // channel ranking for analysis
  tausfc pk9real,                       // surface transmittance for blacklisting
#ifdef CANARI
  mf_vertco_type pk1int,                // vertical coordinate type
  mf_log_p pk9real,                     // pressure used in CANARI (Log P)
  mf_stddev pk9real,                    // obs. std dev at bottom layer
#endif //* CANARI *//
  nlayer pk1int,                        // layer number used in reo3 varbc  
);

CREATE TABLE errstat AS (
  final_obs_error pk9real,              // FINAL OBSERVATION ERROR
  obs_error pk9real,                    // OBSERVATION ERROR
  repres_error pk9real,                 // REPRESENTATIVENESS ERROR
  pers_error pk9real,                   // PERSISTENCE ERROR
  fg_error pk9real,                     // FIRST GUESS ERROR
  obs_ak_error pk9real,                 // OBSERVATION ERROR WITHOUT CONTRIBUTION FROM PROFILE ERROR
  obs_corr_ev[$NUMEV] pk9real,          // OBS. ERR. CORRELATION EIGENVECTORS
  obs_corr_mask pk1int,                 // OBS. ERROR CORRELATION MASK
);

// The following declares up to $NMXUPD update-tables with
// the naming convention update_1, update_2, ..., update_<$NMXUPD>.
// Each of them has got exactly the same attributes.
// Note: It is up to the software to decide how many of these tables will
// actually be filled !!

CREATE TABLE update[1:$NMXUPD] AS (
  initial pk9real,             // OBS. MINUS UPD. U INITIAL VALUE
  hires pk9real,               // OBS. MINUS UPD. U HIGH RES. VALUE
  lores pk9real,               // OBS. MINUS UPD. U LOW RES. VALUE
  final pk9real,               // OBS. MINUS UPD. U FINAL VALUE
  obsens[1:2] pk9real,        // Yannick - Note: hardcoded #2 ;-(
);

CREATE TABLE atovs_body AS (
  mwemis_atlas[4] pk9real,              //  microwave emiss. from atlas under construction mean/std  - mean/std
  mwemis_sat[2] pk9real,                //  microwave emissivity from satellite tbs  new/old
  mwskin[2] pk9real,                    //  microwave skin temperature  new/old
  mwatmo_trans pk9real,                 //  atmospheric transmissivity
);

#ifdef ECMA
CREATE TABLE ssmi_body AS (
  radcost pk9real,         // 1D VAR RADIANCE COST 
  rad_obs      pk9real,    // new, RADIANCE OBSERVATION
  rad_fg_depar pk9real,    // new, RADIANCE FG DEPARTURE
  rad_an_depar pk9real,    // new, RADIANCE AN DEPARTURE
  rad_obs_err  pk9real,    // new, RADIANCE OBS. ERROR
  rad_bias     pk9real,    // new, RADIANCE BIAS
  rad_fg_3d    pk9real,    // new, RADIANCES AT FG USING 3D MODEL CLOUDS
  rad_4dan     pk9real,    // new, RADIANCES AT 4D AN USING 3D MODEL CLOUDS

  frequency pk9real,       // CHANNEL CENTRE FREQUENCY
  bandwidth pk9real,       // CHANNEL BAND WIDTH
  polarisation pk9real,    // ANTENNA POLARISATION

  press pk9real,           // from mlev, PRESSURE
  temp[2] pk9real,         // from mlev, TEMPERATURE
  q[2] pk9real,            // from mlev, SPEC. HUMIDITY
  rain[2] pk9real,         // new      , LIQUID PRECIP FLUX
  snow[2] pk9real,         // new      , FROZEN PRECIP FLUX.
  clw[2] pk9real,          // new      , CLOUD WATER MIX. RATIO
  ciw[2] pk9real,          // new      , CLOUD ICE MIX. RATIO
  cc [2] pk9real,          // new      , CLOUD COVER, PROF.
  tcwv_fg_err pk9real,         // TCWV FG  -> MDB1DREP
);
#endif //* ECMA *//


#ifdef ECMA
CREATE TABLE scatt_body AS (
  azimuth pk9real,                      // BEAM AZIMUTH ANGLE
  incidence pk9real,                    // BEAM INCIDENCE ANGLE
  Kp pk9real,                           // Kp (INSTRUMENT NOISE; Antenna Noise)
  invresid pk9real,                     // WIND-INVERSION RESIDUAL
  dirskill pk9real,                     // DIRECTIONAL SKILL
  mpc pk1int,                           // MISSING PACKET COUNTER
  Kp_qf pk1int,                         // ASCAT Kp QUALITY FLAG
  sigma0_qf pk1int,                     // SIGMA 0 USABILITY FLAG
  sigma0_sm pk9real,                    // EFFECTIVE SIGMA0 FOR SOIL MOISTURE
  soilmoist_sd pk9real,                 // SOIL MOISTURE STD ERROR
  soilmoist_cf  pk1int,                 // SOIL MOISTURE CORRECTION FLAG
  soilmoist_pf  pk1int,                 // SOIL MOISTURE PROCESSING FLAG
  land_fraction pk9real,                // ASCAT LAND FRACTION
#ifdef BOM
  sel_wnd_indx pk1int,                  // 021102 INDEX OF SELECTED WIND VECTOR
  prcp_prob pk9real,                    // 021120 PROBABILITY OF RAIN
#endif
  wetland_fraction pk9real,             // ASCAT WETLAND FRACTION
  topo_complex pk9real,                 // ASCAT TOPOGRAPHIC COMPLEXITY
);
#endif //* ECMA *//

CREATE TABLE radar_body AS (
  flgdyn        pk1int,              // flag  de qualite dynamique
  time          HHMMSS,              // Heure de debut du site associe au pixel
  distance      pk9real,             // distance au radar (m)
  elevation     pk9real,             // elevation 
  polarisation  pk9real,             // polarite
  anaprop       pk1int,              // Indicateur d'anaprop
  reflcost      pk9real,             // fonction cout du 1Dvar
  azimuth       pk9real,             // azimuth (de la mesure (angle N/radar->pixel))
  press          pk9real,         // pression 1Dvar
  temp[2]        pk9real,         // tempe 1Dvar
  q[2]           pk9real,         // humidite specifique 1Dvar
  temp_1dv       pk9real,         // erreur 1Dvar sur temp
  q_1dv          pk9real,         // erreur 1Dvar sur q
);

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

  mie_calib_valid                   pk1int,

  mie_msmnsens  pk9real,
  mie_mszrfreq  pk9real,
  mie_msrspesd  pk9real,
  mie_rpmnsens  pk9real,

  ray_calib_valid                   pk1int,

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
  calib_stepno                        pk1int,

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
