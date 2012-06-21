//
//-- ODB/SQL file 'matchup_update_3.sql'
//
//   Last updated:  26-Mar-2002
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_update_3 AS
  SELECT seqno READONLY,            // r/o
         entryno READONLY,          // r/o
         "*@update[3]"        // update (even if an MDI)
    FROM index, hdr, body , update[3]
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;
