//
//-- ODB/SQL file 'sathdr_screen_atovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_screen_atovs AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         fov,                     // r/o
         zenith,                  // r/o
         bearing_azimuth,         // r/o
         predictor[1:16],         // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
         cldptop[1:3],            // possibly updated
         cldne[1:3],              // possibly updated
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE kset = $kset
     AND obstype = $satem 
     AND obschar.codetype = $atovs
;
