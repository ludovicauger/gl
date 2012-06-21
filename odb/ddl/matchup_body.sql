//
//-- ODB/SQL file 'matchup_body.sql'
//
//   Last updated:  27-Feb-2003
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_body AS
  SELECT seqno  READONLY,            // r/o
         entryno  READONLY,          // r/o
         an_depar@body UPDATED
    FROM timeslot_index, index, hdr, body
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;

