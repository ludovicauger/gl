//
//-- ODB/SQL file 'matchup_hdr.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_hdr AS
  SELECT seqno,                // r/o
         status,               // update
         event1,               // update
    FROM index, hdr
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND status.active
     AND paral($pe, procid)
;
