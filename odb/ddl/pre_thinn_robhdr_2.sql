//
//-- ODB/SQL file 'pre_thinn_robhdr_2.sql'
//
//   Last updated:  05-Mar-2003
//


READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW pre_thinn_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
         obstype,                      // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         sensor,                       // r/o
         statid,                       // r/o
         trlat, trlon,                 // r/o
     	 lat, lon,                     // r/o
         zenith,                       // r/o
         thinningkey[1:$NUMTHBOX] UPDATED,      // u
         thinningtimekey UPDATED       // u
  FROM   timeslot_index, index, hdr, sat, atovs
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satem)
    AND  ((codetype = $atovs)
     OR   (codetype = $atovs))
//  AND  ((obschar.codetype = $atovs)
//   OR   (obschar.codetype = $atovs))
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
