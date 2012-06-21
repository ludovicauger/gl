//
//-- ODB/SQL file 'sathdr_screen_atovs.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW sathdr_screen_atovs AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         fov  READONLY,                     // r/o
         zenith  READONLY,                  // r/o
         bearing_azimuth  READONLY,         // r/o
         predictor[1:16],         // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
         cldptop[1:3],            // possibly updated
         cldne[1:3],              // possibly updated
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
//   AND obschar.codetype = $atovs
;
