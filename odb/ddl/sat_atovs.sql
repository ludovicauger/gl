//
//-- ODB/SQL file 'sat_atovs.sql'
//
//   Last updated:  07-Nov-2002
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sat_atovs AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         predictor[13:14],        // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
         fov  READONLY, zenith  READONLY,             // r/o
    FROM timeslot_index, index, hdr, sat, atovs, atovs_pred
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
//   AND obschar.codetype = $atovs
;
