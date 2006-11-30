//
//-- ODB/SQL file 'black_robody_8.sql'
//
//   Last modified:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robody_8 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         blacklist@body  UPDATED,      // possibly updated (in ECMA)
         anflag  UPDATED,              // possibly updated (in ECMA)
         event1@body  UPDATED,         // possibly updated (in ECMA)
         vertco_type,                  // r/o
         varno,                        // r/o
         ppcode,                       // r/o
         press,                        // r/o
         press_rl,                     // r/o
         aux_1,                        // r/o
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         final_obs_error,              // r/o
         fg_error,                     // r/o
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE	 (obstype = $limb)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
