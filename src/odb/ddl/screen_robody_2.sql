//
//-- ODB/SQL file 'screen_robody_2.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY;

SET $tslot = -1;

CREATE VIEW screen_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
	 rdbflag@body,                 // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         event1@body  UPDATED,         // possibly updated (in ECMA)
         event2@body  UPDATED,         // possibly updated (in ECMA)
         varno,                        // r/o
         press,                        // r/o
	 final_obs_error UPDATED,      // possibly updated (in ECMA)
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
