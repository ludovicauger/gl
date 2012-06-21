//
//-- ODB/SQL file 'new_thinn_robody_8.sql'
//
//   Created:  15-Oct-2007
//

READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW new_thinn_robody_8 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body UPDATED,          // possibly updated (in ECMA)
         event1@body UPDATED,          // possibly updated (in ECMA)
         varno,                        // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satem)
    AND  (codetype = $reo3)
//  AND  (obschar.codetype = $reo3)
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
