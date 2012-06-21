//
//-- ODB/SQL file 'thinn_robody_2.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW thinn_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // r/o
         varno,                        // r/o
         repres_error,                 // r/o
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         press,                        // r/o
         press_rl,                     // r/o
  FROM   index, hdr, body, errstat, update
  WHERE	 (obstype = $satem)
    AND  (obschar.codetype = $atovs)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
