//
//-- ODB/SQL file 'black_scatt.sql'
//
//   Created:  03-March-2009 Hans Hersbach, ECMWF
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_scatt AS
  SELECT
     gen_centre,                    // r/o
     gen_subcentre,                 // r/o
     datastream                     // r/o
  FROM   timeslot_index, index, hdr, sat
  WHERE  (obstype = $scatt)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
