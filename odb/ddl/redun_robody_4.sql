//
//-- ODB/SQL file 'redun_robody_4.sql'
//
//   Last updated:  07-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         varno,                        // r/o
         press,                        // r/o
  FROM   index, hdr, body
  WHERE	 (obstype = $airep)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
