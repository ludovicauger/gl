//
//-- ODB/SQL file 'sufger_robody_1.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW sufger_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         status@body,                  // possibly updated
         event1@body,                  // r/o
         press,                        // r/o
         press_rl,                     // r/o
         fg_depar  UPDATED,                     // possibly updated (in ECMA)
         fg_error  UPDATED,                     // possibly updated (in ECMA)
  FROM   index, hdr, body, errstat
  WHERE	 (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
