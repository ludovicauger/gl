//
//-- ODB/SQL file 'pre_thinn_robhdr_6.sql'
//
//   Last updated:  08-Nov-2007
//

READONLY;

SET $obstype = -1;
SET $codetype = -1;
SET $tslot = -1;

CREATE VIEW pre_thinn_robhdr_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
         obstype,                      // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         sensor,                       // r/o
         trlat, trlon,                 // r/o
         lat, lon,                     // r/o
         thinningkey[1:$NUMTHBOX] UPDATED,      // u
         thinningtimekey UPDATED       // u
  FROM   timeslot_index, index, hdr
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  ( obstype = $obstype )
    AND  (codetype = $codetype)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
