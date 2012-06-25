//
//-- ODB/SQL file 'satbody_allsky.sql'
//
//   New:  05-May-2010
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW satbody_allsky AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
       tbvalue@allsky_body,
       tbvaluead@allsky_body,
       tbvaluetl@allsky_body,
       datum_tbflag@allsky_body UPDATED,
    FROM timeslot_index, index, hdr, sat, allsky, allsky_body
   WHERE (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
     AND kset = $kset
     AND obstype = $satem AND codetype = $ssmi
;
