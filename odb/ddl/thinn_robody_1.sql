//
//-- ODB/SQL file 'thinn_robody_1.sql'
//
//   Last updated:  05-Apr-2002
//

READONLY;

SET $tslot = -1;

CREATE VIEW thinn_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body UPDATED,                  // possibly updated (in ECMA)
         event1@body UPDATED,                  // possibly updated (in ECMA)
         varno,                        // r/o
  FROM   index, hdr, body
  WHERE	 (obstype = $satem)
    AND  ((obschar.codetype = $rtovs)
    OR    (obschar.codetype = $tovs))
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
