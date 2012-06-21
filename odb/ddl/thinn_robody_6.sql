//
//-- ODB/SQL file 'thinn_robody_6.sql'
//
//   Last updated:  08-Nov-2007
//

READONLY;

SET $obstype = -1;
SET $codetype = -1;
SET $tslot = -1;


CREATE VIEW thinn_robody_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body  UPDATED,                  // possibly updated (in ECMA)
         event1@body  UPDATED,                  // possibly updated (in ECMA)
         varno,                        // r/o
  FROM   timeslot_index, index, hdr, body
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  ( obstype = $obstype )
    AND  (codetype = $codetype)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
