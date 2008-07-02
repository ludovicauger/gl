//
//-- ODB/SQL file 'black_robody_4.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robody_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         blacklist@body  UPDATED,      // possibly updated (in ECMA)
         anflag  UPDATED,              // possibly updated (in ECMA)
    	 event1@body  UPDATED,         // possibly updated (in ECMA)
         rdbflag@body,                 // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         ppcode,                       // r/o
         press,                        // r/o
         press_rl,                     // r/o
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         final_obs_error UPDATED,      // possibly updated (in ECMA)
         fg_error,                     // r/o
	 tausfc,                       // possibly updated
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE	 (obstype = $satem)
    AND  (codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
