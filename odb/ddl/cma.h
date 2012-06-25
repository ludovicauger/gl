//
//  Data layout (schema) for CY35R2 : 
//
//  ECMASCR & ECMA table hierarchy:
//
//      1  desc
//      2  +---> poolmask
//      3  +---> timeslot_index
//      4  |     +---> index
//      5  |     |     +---> hdr
//      6  |     |     |     +---> sat
//      7  |     |     |     |     +---> radiance
//      8  |     |     |     |     |     +---> allsky
//      9  |     |     |     |     |           +---> allsky_body
//     10  |     |     |     |     |     +---> co2_sink
//     11  |     |     |     |     |     +---> cloud_sink
//     12  |     |     |     |     |     +---> surfemiss
//     13  |     |     |     |     |           +---> surfemiss_body
//     14  |     |     |     |     |     +---> iasi
//     15  |     |     |     |     +---> reo3
//     16  |     |     |     |     |     +---> reo3_body
//     17  v     v     v     v     +---> satob
//     18  |     |     |     |     +---> scatt
//     19  |     |     |     |     |     +---> scatt_body
//     20  |     |     |     |     +---> ssmi
//     21  |     |     |     |     |     +---> ssmi_body
//     22  |     |     |     |     +---> atovs
//     23  |     |     |     |     |     +---> atovs_pred
//     25  |     |     |     |     +---> limb
//     26  |     |     |     |     +---> aeolus_hdr
//     27  |     |     |     |     !     +---> aeolus_hdr_cal
//     28  |     |     |     |     |     +---> aeolus_1b
//     29  |     |     |     |     |     +---> aeolus_auxmet
//     30  |     |     |     |     |     +---> aeolus_2b
//     31  |     |     |     |     +---> radar_station
//     32  |     |     |     |     +---> radar            
//     33  |     |     |     |     |     +---> radar_body 
//     34  |     |     !     !     +---> smos
//     35  |     |     |     +---> bufr
//     36  |     |     |     +---> body
//     37  |     |     |     +---> auxiliary
//     38  |     |     |     +---> errstat
//     39  |     |     |     +---> update_1
//     40  |     |     |     +---> update_2
//     41  |     |     |     +---> update_3
//
//  CCMA table hierarchy:
//
//
//      1  desc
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
//     14  |     |     |     |     +---> limb
//     15  |     |     |     |     +---> radar_station
//     16  |     |     |     |     +---> radar            
//     17  |     |     |     |     |     +---> radar_body 
//     18  !     !     !     !     +---> smos
//     19  |     |     |     +---> body
//     20  |     |     |     +---> errstat
//     21  |     |     |     +---> update_1
//     22  |     |     |     +---> update_2
//     23  |     |     |     +---> update_3
//
// Variables
//

SET  $NMXUPD = 3; // Maximum number of updates supported with this layout (min = 1 & max = 10)

SET  $NMXENKF  = 10; // Maximum number of ensembles

SET  $NUMAUX = 9; // No. of auxiliary obsvalue's per body; aux1 ==> aux[$NUMAUX]
SET  $NUMTHBOX = 3; // No. of thinning boxes (see also ifs/module/yomdb.F90)
SET  $NUMEV = 1;  // Maximum number of retained eigenvectors of obs. err. corr. matrix
SET  $NUMAEOLUSCALIBSTEPS = 60; // No. of Aeolus calibration steps, ideally 60.
SET  $NUMAEOLUSSPECTROM   = 20; // No. of Aeolus spectrometer lines, was 18, now 20.

SET  $NUMRAINTBDIAG = 16; // No. of diagnostic output variables for cloud/rain assimilation, 
                          // see JP_NMWAVE_DIAG in IFS/MODULE/YOMDB.F90
SET  $NUMRAINTBP    = 3;  // No of cloud.rain assimilation output variables for polarisation difference
                          // see JP_NMWAVE_P    in IFS/MODULE/YOMDB.F90

// Aligned tables (contain the same no. of rows when requested over the @LINK)
RESET ALIGN;
ALIGN(body,errstat,enkf[1:$NMXENKF],update[1:$NMXUPD],scatt_body,ssmi_body,radar_body,reo3_body, auxiliary_body, allsky_body, surfemiss_body);
ONELOOPER(atovs,atovs_pred);

// @LINKs with maximum jump of one ("one-loopers")
// Rows in these tables have one-to-one correspondence over the @LINK
RESET ONELOOPER;
ONELOOPER(index,hdr);
ONELOOPER(hdr, auxiliary);
ONELOOPER(hdr,sat);
ONELOOPER(hdr,modsurf);
ONELOOPER(sat,radiance,atovs,ssmi,scatt,satob,reo3,limb,radar,radar_station,smos);
ONELOOPER(radiance,allsky, co2_sink, cloud_sink, iasi, surfemiss);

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

#include "type_definitions.h"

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

  inidate YYYYMMDD, // The starting date for the whole assimilation period
  initime HHMMSS,   // The starting time for the whole assimilation period 

  creadate YYYYMMDD, // Creation date
  creatime HHMMSS,   // Creation time
  creaby   string,   // Created by whom (username)

  moddate YYYYMMDD,  // Modification date
  modtime HHMMSS,    // Modification time
  modby   string,    // Modified by whom (username)

  mxup_traj pk1int,  // max. no. of updates for this database (= $MXUP_TRAJ)
  numtsl pk1int,     // total number of timeslots

  poolmask @LINK,
  timeslot_index @LINK,  

  latlon_rad pk1int, // ==1 if (lat,lon) is in radians, ==0 if in degrees 

  // Ensemble Data Assimilation (enda)-setup
  enda_member     pk1int, // enda-member number : 0=control, >0 member#
);

CREATE TABLE poolmask AS (
  timeslot pk1int,                 // Timeslot number
  obstype pk1int,                  // IFS Observation type
  codetype pk1int,                 // IFS Codetype
  sensor pk1int,                   // IFS Local Satellite Sensor (not necessarily WMO)
  bufrtype pk1int,                 // WMO BUFR type
  subtype pk1int,                  // WMO BUFR subtype
  satellite_instrument pk1int,     // WMO satellite sensor (same as satellite_instrument@hdr)
  poolno pk1int,                   // Pool number
  hdr_count pk1int,                // Number of reports
  body_count pk1int,               // Number of datum
  max_bodylen pk1int,              // Maximum number of datum
);

CREATE TABLE timeslot_index AS ( // More direct access to time slot data
  timeslot pk1int,    // Timeslot number
  enddate  YYYYMMDD,  // End date of the timeslot
  endtime  HHMMSS,    // End time of the timeslot
  index @LINK,
);

CREATE TABLE index AS (
  target pk1int,      // Target pool number for CCMA
  procid pk1int,      // Normally the same as pool number (in ECMA)
  timeslot pk1int,    // Timeslot number
  kset pk1int,        // kset as from ECSET
  abnob pk1int,       // ECxxx-array pointer
  mapomm pk1int,      // GOMxxx-array pointer 
  hdr @LINK,  
);

#include "hdr.h"
#include "enkf.h"

#ifdef ECMA
CREATE TABLE bufr AS (
  msg bufr,           // BUFR-data in bulk 4-byte chunks 
);
#endif //* ECMA *//

#include "sat.h"

#include "modsurf.h"

#include "radiance.h"
#include "allsky.h"
#include "co2_sink.h"
#include "cloud_sink.h"
#include "iasi.h"
#include "surfemiss.h"
#include "auxiliary.h"

#include "resat.h"

#include "satob.h"

CREATE TABLE atovs AS (

// Don't know what to do with these entries... Will be moved in a sub-table in radiance after it is clarified...
  cldptop[1:3] pk9real,                 // Why 3 values??? CLOUD TOP PRESS. FROM TOVS HIRS RADIANCES
  cldne[1:3] pk9real,                   // Why 3 values??? CLOUD EMISSIVITY FROM TOVS HIRS RADIANCES

  cldcover pk1int,                      // CLOUD PERCENTAGE FROM VISNIR FOR AIRS

#ifdef ECMA
// amsua and amsub and mhs  - Should it be in modsurf table?
  clw pk9real,                          // model integrated cloud liquid water (kg/m**2)
  ciw pk9real,                          // model integrated cloud ice water (kg/m**2)


#endif //* ECMA *//
  atovs_pred @LINK,                     // will disappear...
);

CREATE TABLE atovs_pred AS (
  predictor_3 pk9real,                // to be removed...
  predictor_5 pk9real,                // to be removed...
  predictor_9 pk9real,                // to be removed...
  predictor_10 pk9real,                // to be removed...
  predictor_11 pk9real,                // to be removed...
  predictor_12 pk9real,                // to be removed...
  predictor_13 pk9real,                // to be removed...
  predictor_14 pk9real,                // to be removed...
  predictor_15 pk9real,                // to be removed...
  predictor_16 pk9real,                // to be removed...

// to be clarified. so many different skintemp...
  skintemp[$NMXUPD] pk9real,            // SKIN TEMPERATURE, per NRESUPD
);

#include "scatt.h"

#include "ssmi1d.h"

#include "smos.h"

CREATE TABLE radar_station AS (
  ident          pk1int,          // radar identifier 
  type           string,          // type of radar 

// Should be named something like latrad if different to lat, etc.? Why is it different?
// To be clarified by Meteo-France
  lat            pk9real,         // latitude of the radar
  lon            pk9real,         // longitude of the radar
  stalt          pk9real,         // altitude of the radar
  antenht        pk9real,         // height of the antenna 
  beamwidth      pk9real,         // aperture at 3dBz
  frequency      pk9real,         // pulse frequency 
);

#include "radar.h"

-- The following depends on rtlimb instruments (jpmxtan in mod_rtlimb_cparam),
-- so watch for it!
SET $mx_limb_tan = 17;

CREATE TABLE limb AS (
  ntan pk1int,                           // Number of sweeps
  ztan[$mx_limb_tan] pk9real,            // Tangent height
  ptan[$mx_limb_tan] pk9real,            // Tangent pressure
  thtan[$mx_limb_tan] pk9real,           // Along-orbit angle, relative to lat/long
#ifdef ECMA
  cloud_index[$mx_limb_tan] pk9real,     // Remedios & Spang cloud index
  window_rad[$mx_limb_tan] pk9real,      // Radiance in 960.7 cm-1 channel
#endif //* ECMA *//
);

#include "body.h"

// To be cleaned. Not sure we need this table.
CREATE TABLE errstat AS (
  final_obs_error pk9real,              // FINAL OBSERVATION ERROR (combination of Prescribed and persistence errors)
  obs_error pk9real,                    // Prescribed observation error
  repres_error pk9real,                 // REPRESENTATIVENESS ERROR
  pers_error pk9real,                   // PERSISTENCE ERROR
  fg_error pk9real,                     // FIRST GUESS ERROR

// very specific to resat... why everybody has it?
  obs_ak_error pk9real,                 // OBSERVATION ERROR WITHOUT CONTRIBUTION FROM PROFILE ERROR

  obs_corr_ev[$NUMEV] pk9real,          // OBS. ERR. CORRELATION EIGENVECTORS
  obs_corr_mask pk1int,                 // OBS. ERROR CORRELATION MASK
);

// The following declares up to $NMXUPD update-tables with
// the naming convention update_1, update_2, ..., update_<$NMXUPD>.
// Each of them has got exactly the same attributes.
// Note: It is up to the software to decide how many of these tables will
// actually be filled !!

// To be cleaned!!! These table should be used to make sure we can restart an IFS task
// without having to store the entire CCMA/ECMAs.
CREATE TABLE update[1:$NMXUPD] AS (
  initial pk9real,             // OBS. MINUS UPD. U INITIAL VALUE
  hires pk9real,               // OBS. MINUS UPD. U HIGH RES. VALUE (filled by each trajectory)
  lores pk9real,               // OBS. MINUS UPD. U LOW RES. VALUE  (filled by each minimisation)
  final pk9real,               // OBS. MINUS UPD. U FINAL VALUE     (filled by each minimisation)
  obs_diags[1:2] pk9real,      // Diagnostics in observation space (Yannick - Note: hardcoded #2 ;-()
);


#include "aeolus.h"

