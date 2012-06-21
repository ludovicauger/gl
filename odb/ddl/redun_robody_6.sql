//
//-- ODB/SQL file 'redun_robody_6.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robody_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         event1@body  UPDATED,         // possibly updated (in ECMA)
         anflag,                       // r/o
         level,                        // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         press,                        // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE	 obstype IN ($temp, $pilot)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
