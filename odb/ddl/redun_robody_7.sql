//
//-- ODB/SQL file 'redun_robody_7.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_7 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,                  // possibly updated (in ECMA)
         event1@body  UPDATED,                  // possibly updated (in ECMA)
         varno  UPDATED,                        // possibly updated (in ECMA)
         press,                        // r/o
         obsvalue,                     // r/o
  FROM   index, hdr, body
  WHERE	 (obstype = $temp OR obstype = $synop)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
