//
//-- ODB/SQL file 'matchup_update_2.sql'
//
//   Last updated:  29-Aug-2001
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_update_2 AS
  SELECT seqno READONLY,            // r/o
         entryno READONLY,          // r/o
         "*@update[2]"        // update (even if an MDI)
    FROM index, hdr, body , update[2]
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;
