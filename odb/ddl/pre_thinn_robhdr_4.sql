//
//-- ODB/SQL file 'pre_thinn_robhdr_4.sql'
//
//   Last updated:  05-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW pre_thinn_robhdr_4 AS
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
         comp_method,                  // r/o
         dataproc,                     // r/o
         trlat, trlon,                 // r/o
     	 lat, lon,                     // r/o
         thinningkey[1:$NUMTHBOX] UPDATED,      // u
         thinningtimekey UPDATED       // u
  FROM   timeslot_index, index, hdr, sat, satob
  WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
    AND  (obstype = $satob)
    AND  ((codetype =  88)
    OR    (codetype =  89)
    OR    (codetype =  90))
//  AND  ((obschar.codetype =  88)
//  OR    (obschar.codetype =  89)
//  OR    (obschar.codetype =  90))
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
