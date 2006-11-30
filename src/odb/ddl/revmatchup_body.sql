//
//-- ODB/SQL file 'revmatchup_body.sql'
//
//   Last updated:  27-Jan-2005
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW revmatchup_body AS
  SELECT seqno  READONLY,            // r/o
         entryno  READONLY,          // r/o
         anflag@body UPDATED,
         status@body UPDATED,
         event1@body UPDATED,
         fg_check_1@body UPDATED,
         fg_check_2@body UPDATED,
         an_depar@body UPDATED,
    FROM timeslot_index, index, hdr, body
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, target)
;

