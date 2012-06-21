//
//-- ODB/SQL file 'thinn_robody_3.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW thinn_robody_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         varno,                        // r/o
  FROM   index, hdr, body, errstat, update
  WHERE	 (obstype = $satem)
    AND  (obschar.codetype = $ssmi)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
