//
//-- ODB/SQL file 'black_robody_5.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robody_5 AS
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
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         final_obs_error,              // r/o
         fg_error,                     // r/o
  FROM   index, hdr, body, errstat
  WHERE	 (obstype = $satem)
    AND   ((codetype = $rtovs) OR (codetype = $tovs))
//  AND   ((obschar.codetype = $rtovs) OR (obschar.codetype = $tovs))
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
