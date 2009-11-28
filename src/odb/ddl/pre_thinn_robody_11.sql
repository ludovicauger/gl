//
//-- ODB/SQL file 'pre_thinn_robody_11.sql'
//

READONLY;

SET $tslot = -1;

CREATE VIEW pre_thinn_robody_11 AS
  SELECT entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         varno,                        // r/o
         fg_depar,                     // r/o
         obs_error                     // r/o
  FROM   timeslot_index, index, hdr, body, errstat
    WHERE  (obstype = $radar)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
