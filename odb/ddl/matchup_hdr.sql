//
//-- ODB/SQL file 'matchup_hdr.sql'
//
//   Last updated:  28-Jan-2005
//

SET $tslot = -1;
SET $pe = 0;
SET $kset = 1; // Here: the smallest procid (=global poolno) of the obs.grp.

CREATE VIEW matchup_hdr AS
  SELECT seqno  READONLY,      // r/o
         status,               // update
         event1,               // update
    FROM timeslot_index, index, hdr
   WHERE target > 0
     AND (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active
     AND paral($pe, procid - $kset + 1)
;
