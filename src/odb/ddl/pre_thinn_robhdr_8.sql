//
//-- ODB/SQL file 'pre_thinn_robhdr_8.sql'
//
//   Last updated:  13-Aug-2004
//


READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW pre_thinn_robhdr_8 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
//       obschar,                      // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         obstype,                      // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         sensor,                       // r/o
         statid,                       // r/o
         trlat, trlon,                 // r/o
     	 lat, lon,                     // r/o
         thinningkey[1:$NUMTHBOX] UPDATED,      // u
         thinningtimekey UPDATED       // u
  FROM   timeslot_index, index, hdr, sat, reo3
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satem)
    AND  (codetype = $reo3)
//  AND  (obschar.codetype = $reo3)
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
