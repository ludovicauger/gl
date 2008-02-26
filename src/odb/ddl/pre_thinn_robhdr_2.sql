//
//-- ODB/SQL file 'pre_thinn_robhdr_2.sql'
//
//   Last updated:  05-Mar-2003
//


READONLY;

SET $tslot = -1;
SET $ksensor_v = 0; // Must be initialized to zero

CREATE VIEW pre_thinn_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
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
         scanline,                     // r/o
         thinningkey[1:$NUMTHBOX] UPDATED,      // u
         thinningtimekey UPDATED       // u
  FROM   timeslot_index, index, hdr, sat, atovs
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satem)
    AND  ((codetype = $atovs)
     OR   (codetype = $atovs))
    AND  (in_vector(sensor, $ksensor_v))
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
