//
//-- ODB/SQL file 'matchup_update_1.sql'
//
//   Last updated:  27-Feb-2003
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_update_1 AS
  SELECT seqno READONLY,            // r/o
         entryno READONLY,          // r/o
         "*@update[1]"        // update (even if an MDI)
    FROM timeslot_index, index, hdr, body , update[1]
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;
