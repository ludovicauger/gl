//
//-- ODB/SQL file 'matchup_hdr.sql'
//
//   Last updated:  17-May-2001
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_hdr AS
  SELECT seqno  READONLY,      // r/o
         status,               // update
         event1,               // update
    FROM index, hdr
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND status.active
     AND paral($pe, procid)
;
