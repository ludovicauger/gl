//
//-- ODB/SQL file 'redun_robody_3.sql'
//
//   Last updated:  07-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,                  // possibly updated (in ECMA)
  FROM   index, hdr, body
  WHERE	 (obstype = $synop)
    AND  (codetype = 21
    OR    codetype = 22
    OR    codetype = 23
    OR    codetype = 24)
//  AND  (obschar.codetype = 21
//  OR    obschar.codetype = 22
//  OR    obschar.codetype = 23
//  OR    obschar.codetype = 24)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
