//
//-- ODB/SQL file 'redun_robody_2.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,                  // possibly updated (in ECMA)
         event1@body  UPDATED,                  // possibly updated (in ECMA)
         varno  UPDATED,                        // possibly updated (in ECMA)
  FROM   index, hdr, body
  WHERE	 ((obstype = $synop) OR (obstype = $dribu) OR (obstype = $temp )
     OR  (obstype = $paob ))
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
