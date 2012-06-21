//
//  Data layout (schema) for CY25
//
//  ECMA/ECMASCR table hierarchy:
//
//    1  desc
//    2  +---> ddrs
//    3  +---> index
//    4  |     +---> hdr
//    5  |     |     +---> sat
//    6  |     |     |     +---> reo3
//    7  |     |     |     +---> satob
//    8  |     |     |     +---> scatt
//    9  |     |     |     |     +---> scatt_body
//   10  |     |     |     +---> ssmi
//   11  v     v     v     v     +---> ssmi_slev
//   12  |     |     |     |     +---> ssmi_mlev
//   13  |     |     |     |     +---> ssmi_body
//   14  |     |     |     +---> atovs
//   15  |     |     |     |     +---> atovs_pred
//   16  |     |     |     +---> rtovs
//   17  |     |     |     |     +---> rtovs_pred
//   18  |     |     |     |     +---> rtovs_slev
//   19  |     |     |     |     +---> rtovs_mlev
//   20  |     |     |     |     +---> rtovs_body
//   21  v     v     +---> body
//   22  |     |     +---> errstat
//   23  |     |     +---> update
//
//  CCMA table hierarchy:
//
//    1  desc
//    2  +---> ddrs
//    3  +---> index
//    4  |     +---> hdr
//    5  |     |     +---> sat
//    6  |     |     |     +---> reo3
//    7  |     |     |     +---> atovs
//    8  |     |     |     |     +---> atovs_pred
//    9  |     |     |     +---> rtovs
//   10  |     |     |     |     +---> rtovs_pred
//   11  v     v     v     v     +---> rtovs_slev
//   12  |     |     |     |     +---> rtovs_mlev
//   13  |     |     +---> body
//   14  |     |     +---> errstat
//   15  |     |     +---> update
//
//  @LINKs with maximum jump of one ("one-loopers"):
//  -1index=hdr
//  -1hdr=sat
//  -1sat=(reo3,atovs,rtovs,rtovs,ssmi,scatt,satob)
//  
//  Aligned tables:
//  -Abody=(update,errstat,rtovs_body,scatt_body,ssmi_body)
//  -Artovs=(rtovs_slev,rtovs_pred)
//  -Aatovs=atovs_pred
//  -Assmi=ssmi_slev
//

//
// Variables
//

SET  $NMXUPD = 3;

#include "mdi.inc"
#include "obstype.inc"
#include "varno.inc"
#include "vertco_type.inc"
#include "ppcode.inc"
#include "sensor.inc"

SET  $BG = 1;
SET  $ADJ = 2;

//
// Type definitions
//


CREATE TYPE obschar_t AS (
  codetype bit10,                        // OBS. CODE TYPE 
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
#endif
);


CREATE TYPE instrm_t = pk9int;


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
  uvar bit1,                            // d'utilisation par le variationnel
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
CREATE TYPE report_event2_t = pk9int;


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
);


#ifdef ECMA
CREATE TYPE datum_event2_t = pk9int;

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
  ddrs @LINK,  
  index @LINK,  
);


CREATE TABLE ddrs AS (
  ddrno pk5int,  
  wordno pk5int,  
  bulkdata pk2real,  
);


CREATE TABLE index AS (
  target pk9int,  
  procid pk9int,  
  tslot pk9int,  
  kset pk9int,  
  abnob pk9int,  
  hdr @LINK,  
);


CREATE TABLE hdr AS (
  seqno int,                            // OBSERVATION SEQUENCE
  obstype pk5int,                       // OBSERVATION TYPE
  obschar OBSCHAR_t,                    // OBSERVATION CHARACTERISTICS
  subtype pk5int,                       // BUFR subtype for reference
  zone pk9int,                          // ... will be used by Meteo France ; check yomdb.F90, too
  date YYYYMMDD,                        // OBS. DATE
  time HHMMSS,                          // OBS. EXACT TIME
  rdbflag REPORT_RDBFLAG_t,             // REPORT'S FLAGS
  status STATUS_t,                      // REPORT'S STATUS
  event1 REPORT_EVENT1_t,               // REPORT'S EVENTS (PART 1)
#ifdef ECMA
  blacklist REPORT_BLACKLIST_t,         // REPORT'S BLACKLIST EVENTS
#endif /* ECMA */
//ifdef CANARI
  sortbox pk9int,                       // SORTING BOX
  sitedep pk9int,                       // site dependent
//endif /* CANARI */
  statid string,                        // STATION ID (CHARACTER*8)
  ident pk5int,                         // Integer equivalent of STATION ID (or zero)
  lat real8,                            // LATITUDE
  lon real8,                            // LONGITUDE
  stalt pk9real,                        // ALTITUDE
  modoro pk9real,                       // MODEL'S OROGRAPHY
  trlat pk9real,                        // TRANSFORMED LAT.
  trlon pk9real,                        // TRANSFORMED LON.
  instspec INSTRM_t,                    // INST. SPEC. WORD POSITIONS
#ifdef ECMA
  event2 REPORT_EVENT2_t,               // REPORT EVENTS (PART 2) WORD POS.
#endif /* ECMA */
  anemoht pk9real,                      // HEIGHT OF ANEMOMETER
  baroht pk9real,                       // HEIGHT OF BAROMETRE
  sensor pk9int,                        // SATELLITE SENSOR INDICATOR
  numlev pk5int,			// No. of distinct pressure levels in bodies
  varno_presence varno_presence_t,        // Variable presence flag
  sat @LINK,  
  body @LINK,  
  errstat @LINK,  
  update @LINK,  
);


CREATE TABLE sat AS (
  satid pk5int,                        // Integer equivalent to satellite id
  reo3  @LINK,  
  satob @LINK,  
#ifdef ECMA
  scatt @LINK,  
  ssmi @LINK,  
#endif /* ECMA */
  atovs @LINK,  
  rtovs @LINK,  
);

CREATE TABLE reo3 AS (
  instrument_type pk9int,               // SATELLITE INSTRUMENT
  product_type pk5int,                  // PRODUCT TYPE FOR RETRIEVED ATMOSPHERIC GASES
  lat_fovcorner[1:4] pk9real,           // LATITUDE FIELD OF VIEW CORNER 1-4
  lon_fovcorner[1:4] pk9real,           // LONGITUDE FIELD OF VIEW CORNER 1-4
  solar_elevation pk9real,              // SOLAR ELEVATION
  fov pk9int,                           // FIELD OF VIEW NUMBER
  cloud_cover pk9real,                  // CLOUD COVER
  cloud_top_press pk9real,              // PRESSURE AT TOP OF CLOUD
  quality_retrieval pk5int,             // QUALITY OF RETRIEVAL
  number_layers pk9int,                 // NUMBER OF RETRIEVED LAYERS
);

CREATE TABLE satob AS (
  comp_method pk9int,                   // CLOUD MOTION COMP. METHOD
  instdata pk9int,                      // INS. DATA USED IN PROC.
  dataproc pk9int,                      // DATA PROC. TECHNIQUE USED
  QI[3] pk9int,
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
  weight[50] pk9real,                  // Weight for obs operator (note hardwiring - see jpmx_satob_weight in module parcma)
);


CREATE TABLE rtovs AS (
#ifdef ECMA
  solar_elevation pk9real,              // SOLAR ELEVATION
  numchan pk9int,                       // SAT. CHANNEL(S) USED IN COMPUTATION
  dataproc pk9int,                      // SAT. DATA PROCESSING TECHNIQUE USED
  loc_counter pk9int,                   // SATELLITE LOCATION COUNTER
  vertsign[4] pk9int,  
  ozone pk9real,                        // OZON
  press[2] pk9real,  
  cloud_cover pk9int,                   // CLOUD COVER
  landsea pk9int,                       // LAND/SEA QUALIFIER
  landsurf_height pk9real,              // HEIGHT OF LAND SURFACE
  skintemp pk9real,                     // SKIN TEMPERATURE
  iterno_1dvar pk9int,                  // 1D VAR ITERATION NUMBER
  error_1dvar pk9int,                   // 1D VAR ERROR(S)
  channel_1dvar[0:1] pk9int,  
  presat_flags pk9int,                  // PRESAT SUMMARY FLAGS
  iterno_conv_1dvar pk9int,             // 1D VAR NO. OF ITER. FOR CONVERGENCE
  failure_1dvar pk9int,                 // 1D VAR FAILURE INDICATOR
#endif /* ECMA */
#ifdef CCMA
  loc_counter pk9int,                   // SATELLITE LOCATION COUNTER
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
  scanline pk9int,                      // SCAN LINE NUMBER                   
  fov pk9int,                           // FIELD OF VIEW NUMBER               
  station_height pk9real,               // HEIGHT OF STATION         
  zenith pk9real,                       // SATELLITE ZENITH ANGLE 
  bearing_azimuth pk9real,              // BEARING OR AZIMUTH
  solar_zenith pk9real,                 // SOLAR ZENITH ANGLE     
  solar_azimuth pk9real,                // SOLAR AZIMUTH
  cldptop[1:3] pk9real,                 // CLOUD TOP PRESS. FROM HIRS RADIANCES
  cldne[1:3] pk9real,                   // CLOUD EMISSIVITY FROM HIRS RADIANCES
  vertsign[3:4] pk9int,  
  landsea pk9int,                       // LAND/SEA QUALIFIER
  landsurf_height pk9real,              // HEIGHT OF LAND SURFACE
  skintemp pk9real,                     // SKIN TEMPERATURE
  press[2:2] pk9real,  
  iterno_1dvar pk9int,                  // 1D VAR ITERATION NUMBER
  error_1dvar pk9int,                   // 1D VAR ERROR(S)
  channel_1dvar[0:1] pk9int,  
  presat_flags pk9int,                  // PRESAT SUMMARY FLAGS
  iterno_conv_1dvar pk9int,             // 1D VAR NO. OF ITER. FOR CONVERGENCE
  failure_1dvar pk9int,                 // 1D VAR FAILURE INDICATOR
#endif /* ECMA */
#ifdef CCMA
  fov pk9int,                           // FIELD OF VIEW NUMBER               
  zenith pk9real,                       // SATELLITE ZENITH ANGLE 
#endif /* CCMA */
  atovs_pred @LINK,  
);


CREATE TABLE atovs_pred AS (
  predictor[16] pk9real,  
  skintemp[$NMXUPD] pk9real,            // SKIN TEMPERATURE, per NRESUPD
);


#ifdef ECMA
CREATE TABLE scatt AS (
  track pk9int,                         // SATELLITE TRACK
  cellno pk9int,                        // CELL NO.
  prodflag pk9int,                      // PRODUCT FLAG
  scatt_body @LINK,  
);


CREATE TABLE ssmi AS (
  orbit pk9int,                         // ORBIT NO.
  scanline pk9int,                      // SCAN LINE NO.
  scanpos pk9int,                       // POSITION NUMBER ALONG SCAN
  typesurf pk9int,                      // TYPE OF SURFACE
  vertsign pk9int,                      // VERTICAL SIGNIFICANCE
  zenith pk9real,                       // ZENITH ANGLE
  lat[3] pk9real,  
  lon[3] pk9real,  
  timequal[3] pk9real,  
  date[3] YYYYMMDD,  
  time[3] HHMMSS,  
  surftype[3] pk9int,  
  vertsign[3] pk9int,  
  temp1[3] pk9real,  
  temp2[3] pk9real,  
  surftype pk9int,                      // SSMI/TRMM SURFACE TYPE   
  QC_surftype pk9int,                   // SURFACE TYPE QC
  iterno_conv_1dvar pk9int,             // NO. OF ITERATIONS FOR CONVERGENCE
  failure_1dvar pk9int,                 // FAILURE INDICATOR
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


CREATE TABLE ssmi_mlev AS (
  press pk9real,                        // PRESSURE
  temp[2] pk9real,  
  q[2] pk9real,  
  clw[2] pk9real,  
);
#endif /* ECMA */


CREATE TABLE body AS (
  varno pk5int,                         // VARIABLE NUMBER
  vertco_type pk5int,                   // VERTICAL COORDINATE TYPE
  rdbflag DATUM_RDBFLAG_t,              // OBSERVATION FLAGS (RDB)
  anflag DATUM_FLAG_t,                  // OBSERVATION FLAGS
  status STATUS_t,                      // OBSERVATION STATUS
  event1 DATUM_EVENT1_t,                // OBSERVATION EVENTS (PART 1)
#ifdef ECMA
  blacklist DATUM_BLACKLIST_t,          // OBSERVATION BLACKLIST EVENTS
#endif /* ECMA */
  entryno pk5int,                       // ENTRY SQ. NO. 
  press pk9real,                        // VERTICAL COORDINATE REFERENCE 1
  press_rl pk9real,                     // VERTICAL COORDINATE REFERENCE 2
  obsvalue real8,                       // OBSERVED VARIABLE
  aux1 pk9real,  
#ifdef ECMA
  event2 DATUM_EVENT2_t,                // DATUM EVENTS (PART 2) WORD POS.
  ppcode pk9int,                        // PRESSURE CODE
  level LEVEL_t,                        // PILOT LEVEL ID.
#endif /* ECMA */
  biascorr pk9real,                     // RADIANCE BIAS CORRECTION
);


CREATE TABLE errstat AS (
  final_obs_error pk9real,              // FINAL OBSERVATION ERROR
  obs_error pk9real,                    // OBSERVATION ERROR
  repres_error pk9real,                 // REPRESENTATIVENESS ERROR
  pers_error pk9real,                   // PERSISTENCE ERROR
  fg_error pk9real,                     // FIRST GUESS ERROR
);


CREATE TABLE update AS (
  an_depar pk9real,                     // OBSERVED MINUS ANALYSED VALUE
  fg_depar pk9real,                     // OBSERVED MINUS FIRST GUESS VALUE
  fg_check[2] pk9real,  
  initial[$NMXUPD] pk9real,             // OBS. MINUS UPD. U INITIAL VALUE
  hires[$NMXUPD] pk9real,               // OBS. MINUS UPD. U HIGH RES. VALUE
  lores[$NMXUPD] pk9real,               // OBS. MINUS UPD. U LOW RES. VALUE
  final[$NMXUPD] pk9real,               // OBS. MINUS UPD. U FINAL VALUE
#ifdef CANARI
  mf_vertco_type pk9int,                // vertical coordonate type
  mf_log_p pk9real,                     // pressure used in CANARI (Log P)
  mf_stddev pk9real,                    // obs. std dev at bottom layer
#endif /* CANARI */
);


#ifdef ECMA
CREATE TABLE rtovs_body AS (
  radcost pk9real,                      // 1D VAR RADIANCE COST 
  depar pk9real,                        // RADIANCE DEPARTURE
);


CREATE TABLE ssmi_body AS (
  radcost pk9real,                      // 1D VAR RADIANCE COST 
  depar pk9real,                        // RADIANCE DEPARTURE
  frequency pk9real,                    // CHANNEL CENTRE FREQUENCY
  bandwidth pk9real,                    // CHANNEL BAND WIDTH
  polarisation pk9real,                 // ANTENNA POLARISATION
);


CREATE TABLE scatt_body AS (
  azimuth pk9real,                      // BEAM AZIMUTH ANGLE
  incidence pk9real,                    // BEAM INCIDENCE ANGLE
  Kp pk9real,                           // Kp (INSTRUMENT NOISE)
  invresid[2] pk9real,  
  dirskill pk9real,                     // DIRECTIONAL SKILL  
);
#endif /* ECMA */
