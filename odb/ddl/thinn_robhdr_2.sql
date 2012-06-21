//
//-- ODB/SQL file 'thinn_robhdr_2.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW thinn_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         status  UPDATED,                       // possibly updated (in ECMA)
         event1  UPDATED,                       // possibly updated (in ECMA)
         sensor,                       // r/o
         statid,                       // r/o
         trlat, trlon,                 // r/o
	 lat, lon,
         zenith                        // r/o
  FROM   timeslot_index, index, hdr, sat, atovs
  WHERE	 (obstype = $satem)
    AND  (obschar.codetype = $atovs)
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
