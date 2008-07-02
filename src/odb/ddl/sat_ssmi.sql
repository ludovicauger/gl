//
//-- ODB/SQL file 'sat_ssmi.sql'
//
//   Last updated:  14-Jul-2006
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sat_ssmi AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         scanpos  READONLY,       // r/o
    FROM timeslot_index, index, hdr, sat, ssmi
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND kset = $kset
     AND obstype = $satem 
     AND codetype = 215
     AND (sensor == 6 OR sensor == 10 OR sensor == 9 OR sensor == 17)
;
