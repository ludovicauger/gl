//
//-- ODB/SQL file 'matchup_update_9.sql'
//
//   Last updated:  27-Feb-2003
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_update_9 AS
  SELECT seqno READONLY,            // r/o
         entryno READONLY,          // r/o
         "*@update[9]"        // update (even if an MDI)
    FROM timeslot_index, index, hdr, body , update[9]
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;
