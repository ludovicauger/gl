//
//-- ODB/SQL file 'thinn_robody_6.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW thinn_robody_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,                  // possibly updated (in ECMA)
         event1@body  UPDATED,                  // possibly updated (in ECMA)
         varno,                        // r/o
  FROM   index, hdr, body
  WHERE	 (obstype = $scatt)
    AND  (obschar.codetype =  122)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
