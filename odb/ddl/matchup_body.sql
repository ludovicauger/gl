//
//-- ODB/SQL file 'matchup_body.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_body AS
  SELECT seqno,                // r/o
         entryno,              // r/o
         status@body,          // update
         event1@body,          // update
	 anflag@body,          // update
         "*@update"            // update (even if an MDI)
    FROM index, hdr, body, update
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;
