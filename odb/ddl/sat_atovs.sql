//
//-- ODB/SQL file 'sat_atovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sat_atovs AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         predictor[13:14],        // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
         fov, zenith,             // r/o
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE kset = $kset
     AND obstype = $satem 
     AND obschar.codetype = $atovs
;
