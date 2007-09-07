//
//-- ODB/SQL file 'sufger_robody_1.sql'
//
//   Last updated:  08-Sep-2006
//

READONLY;

SET $tslot = -1;

CREATE VIEW sufger_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         status@body,                  // possibly updated
         event1@body,                  // r/o
         press,                        // r/o
         press_rl,                     // r/o
         fg_depar  UPDATED,            // possibly updated (in ECMA)
         fg_error  UPDATED,            // possibly updated (in ECMA)
         final_obs_error,              // r/o
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE	 (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
