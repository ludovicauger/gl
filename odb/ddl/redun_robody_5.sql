//
//-- ODB/SQL file 'redun_robody_5.sql'
//
//   Last updated:  07-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_5 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,                  // possibly updated (in ECMA)
  FROM   index, hdr, body
  WHERE	 (obstype = $dribu)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
