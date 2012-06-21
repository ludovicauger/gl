//
//-- ODB/SQL file 'redun_robody_3.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,                  // possibly updated (in ECMA)
  FROM   index, hdr, body
  WHERE	 (obstype = $synop)
    AND  (obschar.codetype = 21
    OR    obschar.codetype = 22
    OR    obschar.codetype = 23
    OR    obschar.codetype = 24)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
