//
//-- ODB/SQL file 'black_gpsro.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_gpsro AS
  SELECT radcurv@gnssro,  // r/o
  FROM   timeslot_index, index, hdr, sat, gnssro
  WHERE	 (obstype = $limb)
    AND  (codetype = $gpsro)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
