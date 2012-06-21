//
//-- ODB/SQL file 'redun_robody_2.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW redun_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         varno,                        // possibly updated (in ECMA)
  FROM   index, hdr, body, errstat, update
  WHERE	 ((obstype = $synop) OR (obstype = $dribu) OR (obstype = $temp )
     OR  (obstype = $paob ))
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
