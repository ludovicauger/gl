//
//  Data layout (schema) for CY26R1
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
//      9  v     v     v     v     +---> satob
//     10  |     |     |     |     +---> satem
//     11  |     |     |     |     +---> scatt
//     12  |     |     |     |     |     +---> scatt_body
//     13  |     |     |     |     +---> ssmi
//     14  |     |     |     |     |     +---> ssmi_slev
//     15  |     |     |     |     |     +---> ssmi_mlev
//     16  |     |     |     |     |     +---> ssmi_body
//     17  |     |     |     |     +---> atovs
//     18  |     |     |     |     |     +---> atovs_pred
//     19  |     |     |     |     +---> rtovs
//     20  v     v     v     v     v     +---> rtovs_pred
//     21  |     |     |     |     |     +---> rtovs_slev
//     22  |     |     |     |     |     +---> rtovs_mlev
//     23  |     |     |     |     |     +---> rtovs_body
//     24  |     |     |     +---> body
//     25  |     |     |     +---> errstat
//     26  |     |     |     +---> update_1
//     27  |     |     |     +---> update_2
//     28  |     |     |     +---> update_3
//     29  |     |     |     +---> bufr
//     30  +---> bufr_tables_desc
//     31  |     +---> bufr_tables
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
//      9  |     |     |     |     +---> satob
//     10  v     v     v     v     +---> atovs
//     11  |     |     |     |     |     +---> atovs_pred
//     12  |     |     |     |     +---> rtovs
//     13  |     |     |     |     |     +---> rtovs_pred
//     14  |     |     |     |     |     +---> rtovs_slev
//     15  |     |     |     |     |     +---> rtovs_mlev
//     16  |     |     |     +---> body
//     17  |     |     |     +---> errstat
//     18  |     |     |     +---> update_1
//     19  |     |     |     +---> update_2
//
// Variables
//

SET  $NMXUPD = 3; // Maximum number of updates supported with this layout

// Aligned tables (contain the same no. of rows when requested over the @LINK)
RESET ALIGN;
ALIGN(body,errstat,update[1:$NMXUPD],rtovs_body,scatt_body,ssmi_body);
ALIGN(rtovs,rtovs_slev,rtovs_pred);
ALIGN(atovs,atovs_pred);
ALIGN(ssmi,ssmi_slev);

// @LINKs with maximum jump of one ("one-loopers")
// Rows in these tables have one-to-one correspondence over the @LINK
RESET ONELOOPER;
ONELOOPER(index,hdr);
ONELOOPER(hdr,sat);
ONELOOPER(sat,atovs,rtovs,rtovs,ssmi,scatt,satob,reo3,satem);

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


CREATE TYPE obschar_t AS (
  codetype bit10,                       // OBS. CODE TYPE 
  instype bit10,                        // INS. TYPE 
  retrtype bit6,                        // RETRIEVAL TYPE 
  datagroup bit6,                       // DATA PROCESSING GROUP
);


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
#endif /* ECMA */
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
  id bit9,                              // PILOT LEV. ID.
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
#endif /* ECMA */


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
#endif /* ECMA */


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
  contam_cld_flag bit1,  // cloud contamination
  contam_rain_flag bit1, // rain contamination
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
#endif /* ECMA */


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
  modby	  string,

  // max. no. of updates for this database (= $MXUP_TRAJ)
  mxup_traj pk1int,

  ddrs @LINK,  
  poolmask @LINK,
  timeslot_index @LINK,  
  index @LINK,  // After timeslot_index intro, this link is needed only for compatibility !!
#ifdef ECMA
  maxsubsetno pk1int,  // Largest multisubset number present (if 0 => no BUFR)
  bufr_tables_desc @LINK,  // Link to BUFR_TABLES_DESC
#endif /* ECMA */
);

#ifdef ECMA
CREATE TABLE bufr_tables_desc AS ( // {B,C,D}zzzyyyxxvv
  table_id string,   // 'B', 'C' or 'D'
  subcentre pk9int,  // zzz
  centre pk9int,     // yyy
  master_version pk9int, // xx
  local_version pk9int,  // vv
  bufr_tables @LINK, // Link BUFR_TABLES (containing mixture of B, C & D-tables)
);
#endif /* ECMA */


#ifdef ECMA
CREATE TABLE bufr_tables AS (
  data bufr, // Just a set of 4-byte sequences after each other
);
#endif /* ECMA */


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
  target pk1int,  
  procid pk1int,  // normally the same as pool number, too
  tslot pk1int,  
  kset pk1int,  
  abnob pk1int,  
  mapomm pk1int,  
  hdr @LINK,  
);


CREATE TABLE hdr AS (
  seqno pk1int,                         // OBSERVATION SEQUENCE
  obstype pk1int,                       // OBSERVATION TYPE
  obschar OBSCHAR_t,                    // OBSERVATION CHARACTERISTICS
  zone pk9int,                          // ... will be used by Meteo France ; check yomdb.F90, too
  date YYYYMMDD,                        // OBS. DATE
  time HHMMSS,                          // OBS. EXACT TIME
  status STATUS_t,                      // REPORT'S STATUS
  event1 REPORT_EVENT1_t,               // REPORT'S EVENTS (PART 1)
  sortbox pk1int,                       // SORTING BOX
  sitedep pk1int,                       // site dependent
  source string,                        // Source ID of obs. (CHARACTER*8) : Re-analysis purposes
  statid string,                        // STATION ID (CHARACTER*8)
  ident pk1int,                         // Integer equivalent of STATION ID (or zero)
  lat pk9real,                          // LATITUDE
  lon pk9real,                          // LONGITUDE
  stalt pk9real,                        // ALTITUDE
  modoro pk9real,                       // MODEL'S OROGRAPHY
  trlat pk9real,                        // TRANSFORMED LAT.
  trlon pk9real,                        // TRANSFORMED LON.
  instspec INSTRM_t,                    // INST. SPEC. WORD POSITIONS
  anemoht pk9real,                      // HEIGHT OF ANEMOMETER
  baroht pk9real,                       // HEIGHT OF BAROMETRE
  sensor pk1int,                        // SATELLITE SENSOR INDICATOR
  numlev pk1int,			// No. of distinct pressure levels in bodies
  numactiveb pk1int,                    // No. of active body entries (i.e. status.active@body == 1)
  varno_presence varno_presence_t,      // Variable presence flag
  sat @LINK,  
  body @LINK,  
  errstat @LINK,  
  update[1:$NMXUPD] @LINK,  
  rdbflag REPORT_RDBFLAG_t,             // REPORT'S FLAGS
  subtype pk1int,                       // BUFR subtype for reference
  bufrtype pk1int,                      // BUFR-type
  satinst pk1int,                       // Satellite sensor/instrument in BUFR/WMO-world
  satname[2] string,                    // Satellite name (2 words, up to 16 bytes)
//thinningkey[3] pk9real,               // Thinning key
  thinningboxkey1 pk9real,               // Thinning box key 1
  thinningboxkey2 pk9real,               // Thinning box key 2
  thinningboxkey3 pk9real,               // Thinning box key 3
  thinningtimekey pk9real,               // Thinning time key
#ifdef ECMA
  blacklist REPORT_BLACKLIST_t,         // REPORT'S BLACKLIST EVENTS
  event2 REPORT_EVENT2_t,               // REPORT EVENTS (PART 2) WORD POS.
  bufr @LINK,                           // Link to BUFR-data
  subsetno pk9int,                      // Multisubset number in BUFR-msg (=0 for single subset)
  station_type pk1int,                  // SYNOP/SHIPs (needed to find out if DRIBU)
  sonde_type pk1int,                    // In order to do bias corr. of TEMPs
#endif /* ECMA */
);

#ifdef ECMA
CREATE TABLE bufr AS (
  msg bufr, // Just a set of 4-byte sequences after each other
);
#endif


CREATE TABLE sat AS (
  satid pk1int,                        // Integer equivalent to satellite id
  reo3  @LINK,  
  satob @LINK,  
#ifdef ECMA
  satem @LINK,  
  scatt @LINK,  
  ssmi @LINK,  
#endif /* ECMA */
  atovs @LINK,  
  rtovs @LINK,  
);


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
);


//SET $mx_satob_weight = 43;
SET $mx_satob_weight = 50;

CREATE TABLE satob AS (
  comp_method pk1int,                   // CLOUD MOTION COMP. METHOD
  instdata pk1int,                      // INS. DATA USED IN PROC.
  dataproc pk1int,                      // DATA PROC. TECHNIQUE USED
  QI[3] pk1int,                         // Quality indicators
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
  p_old pk9real,                        // Originally assigned pressure
  u_old pk9real,                        // U at old pressure
  v_old pk9real,                        // V at old pressure
  weight[$mx_satob_weight] pk9real,     // Weight for obs operator (note hardwiring - see jpmx_satob_weight in module parcma)
);


CREATE TABLE rtovs AS (
#ifdef ECMA
  solar_elevation pk9real,              // SOLAR ELEVATION
  numchan pk1int,                       // SAT. CHANNEL(S) USED IN COMPUTATION
  dataproc pk1int,                      // SAT. DATA PROCESSING TECHNIQUE USED
  loc_counter pk1int,                   // SATELLITE LOCATION COUNTER
  vertsign[4] pk1int,  
  ozone pk9real,                        // OZON
  press[2] pk9real,  
  cloud_cover pk1int,                   // CLOUD COVER
  landsea pk1int,                       // LAND/SEA QUALIFIER
  landsurf_height pk9real,              // HEIGHT OF LAND SURFACE
  skintemp pk9real,                     // SKIN TEMPERATURE
  iterno_1dvar pk1int,                  // 1D VAR ITERATION NUMBER
  error_1dvar pk1int,                   // 1D VAR ERROR(S)
  channel_1dvar[0:1] pk1int,  
  presat_flags pk1int,                  // PRESAT SUMMARY FLAGS
  iterno_conv_1dvar pk1int,             // 1D VAR NO. OF ITER. FOR CONVERGENCE
  failure_1dvar pk1int,                 // 1D VAR FAILURE INDICATOR
#endif /* ECMA */
#ifdef CCMA
  loc_counter pk1int,                   // SATELLITE LOCATION COUNTER
#endif /* CCMA */
  rtovs_pred @LINK,  
  rtovs_slev @LINK,  
  rtovs_mlev @LINK,  
#ifdef ECMA
  rtovs_body @LINK,  
#endif /* ECMA */
);


CREATE TABLE rtovs_slev AS (
#ifdef ECMA
  surfpress[2] pk9real,  
  skintemp[2] pk9real,  
  t2m[2] pk9real,  
  q2m[2] pk9real,  
  mwave_surfemiss[2] pk9real,  
  totcol_ozone[2] pk9real,  
  cloud_top_press[2] pk9real,  
  cloud_amount[2] pk9real,  
#endif /* ECMA */
#ifdef CCMA
  skintemp[2:2] pk9real,  
  mwave_surfemiss[2:2] pk9real,  
#endif /* CCMA */
);


CREATE TABLE rtovs_mlev AS (
#ifdef ECMA
  press pk9real,                        // 1D VAR PRESSURE
  temp[2] pk9real,  
  q[2] pk9real,  
  ozone[2] pk9real,  
#endif /* ECMA */
#ifdef CCMA
  temp[2:2] pk9real,  
#endif /* CCMA */
);


CREATE TABLE rtovs_pred AS (
  predictor[16] pk9real,  
);


CREATE TABLE atovs AS (
#ifdef ECMA
  scanline pk1int,                      // SCAN LINE NUMBER                   
  fov pk1int,                           // FIELD OF VIEW NUMBER               
  station_height pk9real,               // HEIGHT OF STATION         
  zenith pk9real,                       // SATELLITE ZENITH ANGLE 
  bearing_azimuth pk9real,              // BEARING OR AZIMUTH
  solar_zenith pk9real,                 // SOLAR ZENITH ANGLE     
  solar_azimuth pk9real,                // SOLAR AZIMUTH
  cldptop[1:3] pk9real,                 // CLOUD TOP PRESS. FROM HIRS RADIANCES
  cldne[1:3] pk9real,                   // CLOUD EMISSIVITY FROM HIRS RADIANCES
  vertsign[3:4] pk1int,  
  landsea pk1int,                       // LAND/SEA QUALIFIER
  landsurf_height pk9real,              // HEIGHT OF LAND SURFACE
  skintemp pk9real,                     // SKIN TEMPERATURE
  press[2:2] pk9real,  
  iterno_1dvar pk1int,                  // 1D VAR ITERATION NUMBER
  error_1dvar pk1int,                   // 1D VAR ERROR(S)
  channel_1dvar[0:1] pk1int,  
  presat_flags pk1int,                  // PRESAT SUMMARY FLAGS
  iterno_conv_1dvar pk1int,             // 1D VAR NO. OF ITER. FOR CONVERGENCE
  failure_1dvar pk1int,                 // 1D VAR FAILURE INDICATOR
  landsea_obs pk1int,                   //  land/sea surface from obs report
#endif /* ECMA */
#ifdef CCMA
  fov pk1int,                           // FIELD OF VIEW NUMBER               
  zenith pk9real,                       // SATELLITE ZENITH ANGLE 
#endif /* CCMA */
  atovs_pred @LINK,  
);


CREATE TABLE atovs_pred AS (
  predictor[16] pk9real,  
  skintemp[$NMXUPD] pk9real,            // SKIN TEMPERATURE, per NRESUPD
);

#ifdef ECMA
CREATE TABLE satem AS (
  instdata pk1int,                      // INS. DATA USED IN PROC.
  dataproc pk1int,                      // DATA PROC. TECHNIQUE USED
);
#endif /* ECMA */

#ifdef ECMA
CREATE TABLE scatt AS (
  track pk1int,                         // SATELLITE TRACK
  cellno pk1int,                        // CELL NO.
  prodflag pk1int,                      // PRODUCT FLAG
  uwi_esa[2] pk1int,                    // UWI ESA FLAG (2 x actually 12 bit words)
  scatt_body @LINK,  
);
#endif /* ECMA */


#ifdef ECMA
CREATE TABLE ssmi AS (
  orbit pk1int,                         // ORBIT NO.
  scanline pk1int,                      // SCAN LINE NO.
  scanpos pk1int,                       // POSITION NUMBER ALONG SCAN
  typesurf pk1int,                      // TYPE OF SURFACE
  vertsign pk1int,                      // VERTICAL SIGNIFICANCE
  zenith pk9real,                       // ZENITH ANGLE
  lat[3] pk9real,  
  lon[3] pk9real,  
  timequal[3] pk9real,  
  date[3] YYYYMMDD,  
  time[3] HHMMSS,  
  surftype[3] pk1int,  
  vertsign[3] pk1int,  
  temp1[3] pk9real,  
  temp2[3] pk9real,  
  surftype pk1int,                      // SSMI/TRMM SURFACE TYPE   
  QC_surftype pk1int,                   // SURFACE TYPE QC
  iterno_conv_1dvar pk1int,             // NO. OF ITERATIONS FOR CONVERGENCE
  failure_1dvar pk1int,                 // FAILURE INDICATOR
  scattering_1dvar pk9real,             // 1D VAR ESTIMATE OF SCATTERING
  scattering_indep pk9real,             // SSMI/TRMM INDEPENDENT SCATTERING INDEX
  rainrate_1dvar pk9real,               // 1D VAR ESTIMATE OF RAIN RATE (MM/H)
  rainrate_indep pk9real,               // SSMI/TRMM INDEPENDENT ESTIMATE OF RAIN
  tpw_1dvar pk9real,                    // 1D VAR RETRIEVED ERROR FOR TPW
  wspeed_1dvar pk9real,                 // 1D VAR RETRIEVED ERROR FOR WIND SPEED
  clwpath_1dvar pk9real,                // 1D VAR RETRIEVED ERROR FOR CLOUD
  tpw_indep pk9real,                    // INDEPENDENT ESTIMATE OF ERROR FOR TPW
  wspeed_indep pk9real,                 // INDEPENDENT ESTIMATE OF ERROR FOR
  clwpath_indep pk9real,                // INDEPENDENT ESTIMATE OF ERROR FOR
  ssmi_slev @LINK,  
  ssmi_mlev @LINK,  
  ssmi_body @LINK,  
);
#endif /* ECMA */


#ifdef ECMA
CREATE TABLE ssmi_slev AS (
  surfpress[1] pk9real,  
  skintemp[1] pk9real,  
  t2m[1] pk9real,  
  q2m[2] pk9real,  
  pwc[2] pk9real,  
  clw[2] pk9real,  
  u10m[1] pk9real,  
  v10m[1] pk9real,  
  wspeed10m[2:2] pk9real,  
  indep_pwc pk9real,                    // IND. EST. OF PWC
  indep_clw pk9real,                    // IND. EST. OF CLOUD LIQUIED WATER
  indep_wspeed10m pk9real,              // IND. EST. OF 10M WIND SPEED
);
#endif /* ECMA */


#ifdef ECMA
CREATE TABLE ssmi_mlev AS (
  press pk9real,                        // PRESSURE
  temp[2] pk9real,  
  q[2] pk9real,  
  clw[2] pk9real,  
);
#endif /* ECMA */


CREATE TABLE body AS (
  varno pk1int,                         // VARIABLE NUMBER
  vertco_type pk1int,                   // VERTICAL COORDINATE TYPE
  anflag DATUM_FLAG_t,                  // OBSERVATION FLAGS
  status STATUS_t,                      // OBSERVATION STATUS
  event1 DATUM_EVENT1_t,                // OBSERVATION EVENTS (PART 1)
  entryno pk1int,                       // ENTRY SQ. NO. 
  press pk9real,                        // VERTICAL COORDINATE REFERENCE 1
  press_rl pk9real,                     // VERTICAL COORDINATE REFERENCE 2
  obsvalue pk9real,                     // OBSERVED VARIABLE
  aux1 pk9real,  
  biascorr pk9real,                     // RADIANCE BIAS CORRECTION
  rdbflag DATUM_RDBFLAG_t,              // OBSERVATION FLAGS (RDB)
#ifdef ECMA
  blacklist DATUM_BLACKLIST_t,          // OBSERVATION BLACKLIST EVENTS
  event2 DATUM_EVENT2_t,                // DATUM EVENTS (PART 2) WORD POS.
  ppcode pk1int,                        // PRESSURE CODE
  level LEVEL_t,                        // PILOT LEVEL ID.
#endif /* ECMA */
  an_depar pk9real,                     // OBSERVED MINUS ANALYSED VALUE
  fg_depar pk9real,                     // OBSERVED MINUS FIRST GUESS VALUE
  fg_check[2] pk9real,  
// The following 4 entries will be moved into @atovs_body-table, when it becomes available
  cld_fg_depar pk9real,                 //  FG departure for cloudy radiances
  surfemiss pk9real,                    //  surface emissivity
  csr_pclear pk9real,                   //  percentage of clear pixels in mean CSR
  csr_pcloudy pk9real,                  //  percentage of cloudy pixels in mean CSR

  rank_cld pk9real,                     // channel ranking for cloud detection
  rank_an pk9real,                      // channel ranking for analysis
#ifdef CANARI
  mf_vertco_type pk1int,                // vertical coordinate type
  mf_log_p pk9real,                     // pressure used in CANARI (Log P)
  mf_stddev pk9real,                    // obs. std dev at bottom layer
#endif /* CANARI */
);


CREATE TABLE errstat AS (
  final_obs_error pk9real,              // FINAL OBSERVATION ERROR
  obs_error pk9real,                    // OBSERVATION ERROR
  repres_error pk9real,                 // REPRESENTATIVENESS ERROR
  pers_error pk9real,                   // PERSISTENCE ERROR
  fg_error pk9real,                     // FIRST GUESS ERROR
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
);


#ifdef ECMA
CREATE TABLE rtovs_body AS (
  radcost pk9real,                      // 1D VAR RADIANCE COST 
  depar pk9real,                        // RADIANCE DEPARTURE
);
#endif /* ECMA */


#ifdef ECMA
CREATE TABLE ssmi_body AS (
  radcost pk9real,                      // 1D VAR RADIANCE COST 
  depar pk9real,                        // RADIANCE DEPARTURE
  frequency pk9real,                    // CHANNEL CENTRE FREQUENCY
  bandwidth pk9real,                    // CHANNEL BAND WIDTH
  polarisation pk9real,                 // ANTENNA POLARISATION
);
#endif /* ECMA */


#ifdef ECMA
CREATE TABLE scatt_body AS (
  azimuth pk9real,                      // BEAM AZIMUTH ANGLE
  incidence pk9real,                    // BEAM INCIDENCE ANGLE
  Kp pk9real,                           // Kp (INSTRUMENT NOISE; Antenna Noise)
  invresid[2] pk9real,  
  dirskill pk9real,                     // DIRECTIONAL SKILL  
  mpc pk1int,                           // MISSING PACKET COUNTER
  wvc_qf pk1int,                        // WIND VECTOR CELL QUALITY FLAG
  nretr_amb pk1int,                     // NUMBER OF RETRIEVED AMBIGUITIES
);
#endif /* ECMA */
