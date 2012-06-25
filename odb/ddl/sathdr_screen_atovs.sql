//
//-- ODB/SQL file 'sathdr_screen_atovs.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW sathdr_screen_atovs AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         scanpos@radiance  READONLY,                 // r/o
         zenith@sat  READONLY,              // r/o
         azimuth  READONLY,         // r/o
         lsm,
         orography,         // possibly updated
         snow_depth,         // possibly updated
         t2m,         // possibly updated
         albedo,         // possibly updated
         windspeed10m,         // possibly updated
         predictor_3,         // possibly updated
         predictor_5,         // possibly updated
         predictor_9,         // possibly updated
         predictor_10,         // possibly updated
         predictor_11,         // possibly updated
         predictor_12,         // possibly updated
         predictor_13,         // possibly updated
         predictor_14,         // possibly updated
         predictor_15,         // possibly updated
         predictor_16,         // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
         cldptop[1:3],            // possibly updated
         cldne[1:3],              // possibly updated
         solar_zenith@sat   READONLY,      // r/o
         solar_azimuth@sat  READONLY,      // r/o
         clw,
         ciw,
    FROM index, hdr, sat, radiance, atovs, atovs_pred, modsurf
   WHERE kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
;
