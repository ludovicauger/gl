//
//-- ODB/SQL file 'pre_thinn_robody_2.sql'
//
//   Last updated:  05-Mar-2003
//


READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW pre_thinn_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body UPDATED,          // possibly updated (in ECMA)
         event1@body UPDATED,          // possibly updated (in ECMA)
         varno,                        // r/o
         repres_error,                 // r/o
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         press,                        // r/o
         press_rl,                     // r/o
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satem)
//WHERE  (obstype = $satem)
    AND  (codetype = $atovs)
//  AND  (obschar.codetype = $atovs)
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
