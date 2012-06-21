//
//-- ODB/SQL file 'matchup_update_1.sql'
//
//   Last updated:  28-Aug-2001
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_update_1 AS
  SELECT seqno READONLY,            // r/o
         entryno READONLY,          // r/o
         "*@update[1]"        // update (even if an MDI)
    FROM index, hdr, body , update[1]
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;
