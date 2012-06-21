//
//-- ODB/SQL file 'redun_robody_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW redun_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         varno,                        // possibly updated (in ECMA)
  FROM   index, hdr, body, errstat, update
  WHERE	 ((obstype = $synop
    AND   (obschar.codetype = 11
    OR     obschar.codetype = 14
    OR     obschar.codetype = 15))
    OR    obstype = $paob)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
