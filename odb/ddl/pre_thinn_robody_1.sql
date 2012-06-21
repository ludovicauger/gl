//
//-- ODB/SQL file 'pre_thinn_robody_1.sql'
//
//   Last updated:  05-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW pre_thinn_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body UPDATED,          // possibly updated (in ECMA)
         event1@body UPDATED,          // possibly updated (in ECMA)
         varno,                        // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satem)
//WHERE  (obstype = $satem)
    AND  ((obschar.codetype = $rtovs)
    OR    (obschar.codetype = $tovs))
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
