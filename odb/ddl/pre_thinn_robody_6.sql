//
//-- ODB/SQL file 'pre_thinn_robody_6.sql'
//
//   Last updated:  05-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW pre_thinn_robody_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         event1@body  UPDATED,         // possibly updated (in ECMA)
         varno,                        // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $scatt)
//WHERE  (obstype = $scatt)
    AND  (codetype =  122)
//  AND  (obschar.codetype =  122)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
