//
//  Data layout (schema) for CY36R4 : 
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

SET  $BG = 1;
SET  $ADJ = 2;

//
// Type definitions
//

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
);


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

//
// Table definitions (now in a more logical order)
//

CREATE TABLE desc AS (
  expver string,     // MARS key - Experiment ID
  class  string,     // MARS key - ECMWF classification for data
  stream string,     // MARS key - forecasting system used to generate data
  type   string,     // MARS key - type of field used to retrieve data

  andate YYYYMMDD,   // Analysis date
  antime HHMMSS,     // Analysis time

  mxup_traj pk1int,  // max. no. of updates for this database (= $MXUP_TRAJ)
  numtsl pk1int,     // total number of timeslots

  timeslot_index @LINK,

  latlon_rad pk1int, // ==1 if (lat,lon) is in radians, ==0 if in degrees
);

CREATE TABLE timeslot_index AS ( // More direct access to time slot data
  timeslot pk1int,
  index @LINK,
);

CREATE TABLE index AS (
  hdr @LINK,  
);

CREATE TABLE hdr AS (
  seqno                  pk1int,              // OBSERVATION SEQUENCE
  bufrtype               pk1int,              // BUFR-type
  subtype                pk1int,              // BUFR subtype for reference
// Local classification of observation
  groupid                pk1int,              // MARS key - Observation group
  reportype              pk1int,              // MARS key - report type for MAR
  obstype                pk1int,              // OBSERVATION TYPE
  codetype               pk1int,              // OBSERVATION CODE TYPE
  sensor                 pk1int,              // ECMWF SATELLITE LOCAL (RTTOV) SENSOR INDICATOR
  date                   YYYYMMDD,            // OBS. DATE
  time                   HHMMSS,              // OBS. EXACT TIME
  report_status          STATUS_t,            // REPORT'S STATUS
  report_event1          REPORT_EVENT1_t,     // REPORT'S EVENTS (PART 1)
  report_description[4]  string,              // Satellite name (4 words, up to 32 bytes; see suobarea.F90)
  report_rdbflag         REPORT_RDBFLAG_t,    // REPORT'S FLAGS
  lat                    pk9real,            // LATITUDE
  lon                    pk9real,            // LONGITUDE
  radcurv                pk9real,            // radius of curvature
  body                   @LINK,
  errstat                @LINK,             // errstat table to be cleaned...
  update_1               @LINK,             // update tables to be cleaned...
  update_2               @LINK,             // update tables to be cleaned...
);

CREATE TABLE body AS (
  entryno               pk1int,                      // ENTRY SQ. NO.
  obsvalue              pk9real,                     // OBSERVED VARIABLE
  varno                 pk1int,                      // VARIABLE NUMBER
  vertco_type           pk1int,                      // VERTICAL COORDINATE TYPE
  vertco_reference_1    pk9real,                     // VERTICAL COORDINATE REFERENCE 1
// vertco_reference_2 to be cleaned; contained many thing but rarely vertical coordinate reference 2...
  vertco_reference_2    pk9real,                     // VERTICAL COORDINATE REFERENCE 2

// DATUM flags
  datum_anflag          DATUM_FLAG_t,                // OBSERVATION FLAGS
  datum_status          TYPEOF(report_status@hdr),   // New feature; equivalent to old def : "status STATUS_t"
  datum_event1          DATUM_EVENT1_t,              // OBSERVATION EVENTS (PART 1)
  datum_rdbflag         DATUM_RDBFLAG_t,             // OBSERVATION FLAGS (RDB)
  biascorr              pk9real,                     // RADIANCE BIAS CORRECTION
  biasctrl              pk9real,                     // VARIATIONAL BIAS CORRECTION
  an_depar              pk9real,                     // OBSERVED MINUS ANALYSED VALUE
  fg_depar              pk9real,                     // OBSERVED MINUS FIRST GUESS VALUE
  qc_pge                pk9real,                     // VAR QC a posteriori probability of gross error

  fc_sens_obs           pk9real,                     // forecast sensitivity to the observations
  an_sens_obs           pk9real,                     // analysis sensitivity to the obs

);

CREATE TABLE errstat AS (
  obs_error pk9real,
  fg_error pk9real,
);

CREATE TABLE update_1 AS (
  final pk9real,
);

CREATE TABLE update_2 AS (
  hires pk9real,
  final pk9real,
);


