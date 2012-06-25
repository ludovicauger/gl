//
//-- ODB/SQL file 'new_thinn_robhdr_8.sql'
//
//   Last updated:  13-Aug-2004
//

READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW new_thinn_robhdr_8 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
//       obschar,                      // r/o
         codetype,                     // r/o
         instrument_type@hdr,          // r/o
         obstype,                      // r/o
         report_status  UPDATED,       // possibly updated (in ECMA)
         report_event1  UPDATED,       // possibly updated (in ECMA)
         sensor,                       // r/o
         statid,                       // r/o
         trlat, trlon,                 // r/o
         lat, lon,                     // r/o
         thinningkey[1:$NUMTHBOX],     // r/o
         thinningtimekey               // r/o
  FROM   timeslot_index, index, hdr, sat, resat
  WHERE	 (report_status.passive@hdr + report_status.rejected@hdr + report_status.blacklisted@hdr == 0)
    AND  (obstype = $satem)
    AND  (codetype = $resat)
//  AND  (obschar.codetype = $resat)
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR
(timeslot@timeslot_index == $tslot))
;
