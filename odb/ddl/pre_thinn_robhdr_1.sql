//
//-- ODB/SQL file 'pre_thinn_robhdr_1.sql'
//
//   Last updated:  11-Apr-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW pre_thinn_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         status,                       // r/o
         event1,                       // r/o
         dataproc,                     // r/o
         landsea,                      // r/o
         loc_counter,                  // r/o
         trlat, trlon,                 // r/o
	     lat, lon,                     // r/o
         thinningboxkey1 UPDATED,      // u
         thinningboxkey2 UPDATED,      // u
         thinningboxkey3 UPDATED,      // u
         thinningtimekey UPDATED       // u
  FROM   timeslot_index, index, hdr, sat, rtovs
//WHERE	 (status.passive@hdr + status.rejected@hdr + status.blacklisted@hdr == 0)
//  AND  (obstype = $satem)
  WHERE  (obstype = $satem)
    AND  ((obschar.codetype = $rtovs)
    OR    (obschar.codetype = $tovs))
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
