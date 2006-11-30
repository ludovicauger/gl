//
//-- ODB/SQL file 'matchup_update_8.sql'
//
//   Last updated:  27-Feb-2003
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_update_8 AS
  SELECT seqno READONLY,            // r/o
         entryno READONLY,          // r/o
         "*@update[8]"        // update (even if an MDI)
    FROM timeslot_index, index, hdr, body , update[8]
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;
