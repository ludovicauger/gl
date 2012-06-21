//
//-- ODB/SQL file 'screen_robody_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW screen_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         event1@body,                  // possibly updated (in ECMA)
         status@body,                  // possibly updated (in ECMA)
         varno,                        // r/o
         fg_depar,                     // r/o
  FROM   index, hdr, body, errstat, update
  WHERE  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
