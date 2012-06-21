//
//-- ODB/SQL file 'pre_thinn_robody_9.sql'
//
//   Last updated:  18-Dec-2007
//

READONLY;

SET $tslot = -1;

CREATE VIEW pre_thinn_robody_9 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,         // possibly updated (in ECMA)
         event1@body  UPDATED,         // possibly updated (in ECMA)
         varno,                        // r/o
         surfemiss,                    // r/o
         press_rl,                     // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = 10)
//WHERE  (obstype = 10)
    AND  (codetype =  250)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
