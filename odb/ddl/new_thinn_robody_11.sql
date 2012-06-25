//
//-- ODB/SQL file 'new_thinn_robody_11.sql'
//

READONLY;

SET $tslot = -1;

CREATE VIEW new_thinn_robody_11 AS
  SELECT entryno,                      // r/o
         status@body UPDATED,          // possibly updated (in ECMA)
         event1@body UPDATED,          // possibly updated (in ECMA)
         varno,                        // r/o
         fg_depar,                     // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE (obstype = $radar)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
