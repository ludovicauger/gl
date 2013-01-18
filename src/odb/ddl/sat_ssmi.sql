//
//-- ODB/SQL file 'sat_ssmi.sql'
//
//   Last updated:  14-Jul-2006
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sat_ssmi AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         scanpos@radiance  READONLY,    // r/o
    FROM timeslot_index, index, hdr, sat, radiance, allsky
   WHERE (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
     AND kset = $kset
     AND obstype = $satem 
     AND codetype = 215
;
