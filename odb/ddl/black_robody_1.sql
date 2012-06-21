//
//-- ODB/SQL file 'black_robody_1.sql'
//
//   Last updated:  24-Oct-2000
//

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
	 event1@body,                  // possibly updated (in ECMA)
         blacklist@body,               // possibly updated (in ECMA)
         anflag,                       // possibly updated (in ECMA)
         vertco_type,                  // r/o
         varno,                        // r/o
         ppcode,                       // r/o
         press,                        // r/o
         press_rl,                     // r/o
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         final_obs_error,              // r/o
         fg_error,                     // r/o
  FROM   index, hdr, body, errstat, update
  WHERE	 ((obstype = $synop)
     OR  (obstype = $airep)
     OR  (obstype = $dribu)
     OR  (obstype = $temp)
     OR  (obstype = $pilot)
     OR  ((obstype = $satem)
    AND   ((obschar.codetype = 86) OR (obschar.codetype = 186)))
     OR  (obstype = $paob))
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
