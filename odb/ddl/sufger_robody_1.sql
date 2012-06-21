//
//-- ODB/SQL file 'sufger_robody_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW sufger_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         press,                        // r/o
         press_rl,                     // r/o
         fg_depar,                     // possibly updated (in ECMA)
         fg_error,                     // possibly updated (in ECMA)
  FROM   index, hdr, body, errstat, update
  WHERE	 (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
