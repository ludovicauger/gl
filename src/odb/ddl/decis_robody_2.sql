//
//-- ODB/SQL file 'decis_robody_2.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // .. except those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW decis_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         event1@body  UPDATED,         // possibly updated (in ECMA)
         status@body  UPDATED,         // possibly updated (in ECMA)
         anflag  UPDATED,              // possibly updated (in ECMA)
         level,                        // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         ppcode,                       // r/o
         rdbflag@body,                 // r/o
         press  UPDATED,               // possibly updated (in ECMA)
         press_rl,                     // r/o
         obsvalue,                     // r/o
         pers_error,                   // r/o
         final_obs_error  UPDATED,     // possibly updated (in ECMA)
         fg_error UPDATED,             // possibly updated (in ECMA)
         obs_error  UPDATED,           // possibly updated (in ECMA)
	 fg_depar UPDATED,             // possibly updated (in ECMA)
	 biascorr UPDATED,             // possibly updated (in ECMA)
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE	 (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
