//
//-- ODB/SQL file 'pre_thinn_robhdr_5.sql'
//
//   Last updated:  05-Mar-2003
//

READONLY;

SET $tslot = -1;
SET $sensor = -1;

CREATE VIEW pre_thinn_robhdr_5 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
	     date,                     // r/o
	     time,                     // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
         obstype,                      // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         sensor,                       // r/o
         gen_centre,                   // r/o
         QI_1@satob,                   // r/o
         QI_3@satob,                   // r/o
         comp_method,                  // r/o
         trlat, trlon,                 // r/o
         lat, lon,                     // r/o
         thinningkey[1:$NUMTHBOX] UPDATED,      // u
         thinningtimekey UPDATED       // u
  FROM   timeslot_index, index, hdr, sat, satob
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satob)
    AND  (codetype =  90)
    AND  ($sensor == -1 OR sensor == $sensor)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
