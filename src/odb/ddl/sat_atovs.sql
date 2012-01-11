//
//-- ODB/SQL file 'sat_atovs.sql'
//
//   Last updated:  07-Nov-2002
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sat_atovs AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         cldcover READONLY,       // r/o; MUST BECOME FIRST
         predictor_13,        // possibly updated
         predictor_14,        // possibly updated
         predictor_15,        // possibly updated
         predictor_16,        // possibly updated
         cldptop[1:3],            // possibly updated
         cldne[1:3],              // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
         scanpos@radiance  READONLY,       // r/o
         zenith@sat  READONLY,             // r/o
         azimuth@sat  READONLY,    // r/o
         solar_zenith@sat  READONLY,       // r/o
         solar_azimuth@sat  READONLY,      // r/o
    FROM timeslot_index, index, hdr, sat, radiance, atovs, atovs_pred
   WHERE (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
     AND kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
;
