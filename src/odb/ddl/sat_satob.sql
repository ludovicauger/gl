//
//-- ODB/SQL file 'sat_satob.sql'
//
//   Last updated:  07-Nov-2002
//

READONLY;

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sat_satob AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         zenith,            // r/o
         weight[1:$mx_satob_weight],      // r/o
    FROM timeslot_index, index, hdr, sat, satob
   WHERE (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
     AND kset = $kset
     AND obstype = $satob 
;
