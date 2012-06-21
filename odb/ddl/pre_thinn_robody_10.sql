//
//-- ODB/SQL file 'pre_thinn_robody_10.sql'
//

READONLY;

SET $tslot = -1;

CREATE VIEW pre_thinn_robody_10 AS
  SELECT entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         varno,                        // r/o
         fg_depar,                     // r/o
         obs_error                     // r/o
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $radar)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
