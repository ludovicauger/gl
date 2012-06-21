//
//-- ODB/SQL file 'redun_robody_6.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW redun_robody_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         anflag,                       // r/o
         level,                        // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         press,                        // r/o
  FROM   index, hdr, body, errstat, update
  WHERE	 (obstype = $temp OR obstype = $pilot)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
