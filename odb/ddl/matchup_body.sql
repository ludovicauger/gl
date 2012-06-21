//
//-- ODB/SQL file 'matchup_body.sql'
//
//   Last updated:  28-Jan-2005
//

SET $tslot = -1;
SET $pe = 0;
SET $kset = 1; // Here: the smallest procid (=global poolno) of the obs.grp.

CREATE VIEW matchup_body AS
  SELECT seqno  READONLY,            // r/o
         entryno  READONLY,          // r/o
         anflag@body UPDATED,
         status@body UPDATED,
         event1@body UPDATED,
         an_depar@body UPDATED
    FROM timeslot_index, index, hdr, body
   WHERE target > 0
     AND (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid - $kset + 1)
;

