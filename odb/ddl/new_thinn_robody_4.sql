//
//-- ODB/SQL file 'new_thinn_robody_4.sql'
//
//   Created:  16-Oct-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW new_thinn_robody_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body UPDATED,                  // possibly updated (in ECMA)
         event1@body UPDATED,                  // possibly updated (in ECMA)
         varno,                        // r/o
         press,                        // r/o
         obsvalue,                        // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE  (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
   AND   (obstype = $satob)
    AND  ((codetype =  88)
    OR    (codetype =  89)
    OR    (codetype =  90))
//  AND  ((obschar.codetype =  88)
//  OR    (obschar.codetype =  89)
//  OR    (obschar.codetype =  90))
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
