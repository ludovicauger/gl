//
//-- ODB/SQL file 'redun_robody_4.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         varno,                        // r/o
         press,                        // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE	 (obstype = $airep)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
