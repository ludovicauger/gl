//
//-- ODB/SQL file 'redun_robody_4.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW redun_robody_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         press,                        // r/o
  FROM   index, hdr, body, errstat, update
  WHERE	 (obstype = $airep)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
