//
//-- ODB/SQL file 'thinn_robody_2.sql'
//
//   Last updated:  05-Apr-2002
//

READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW thinn_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body UPDATED,                  // possibly updated (in ECMA)
         event1@body UPDATED,                  // possibly updated (in ECMA)
         varno,                        // r/o
         repres_error,                 // r/o
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         press,                        // r/o
         press_rl,                     // r/o
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE	 (obstype = $satem)
    AND  (obschar.codetype = $atovs)
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
