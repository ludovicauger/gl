//
//-- ODB/SQL file 'matchup_body.sql'
//
//   Last updated:  28-Aug-2001
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_body AS
  SELECT seqno  READONLY,            // r/o
         entryno  READONLY,          // r/o
         an_depar@body UPDATED
    FROM index, hdr, body
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND status.active@hdr
     AND status.active@body
     AND paral($pe, procid)
;

