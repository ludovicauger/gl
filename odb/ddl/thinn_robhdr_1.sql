//
//-- ODB/SQL file 'thinn_robhdr_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW thinn_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         status,                       // possibly updated (in ECMA)
         event1,                       // possibly updated (in ECMA)
         dataproc,                     // r/o
         landsea,                      // r/o
         loc_counter,                  // r/o
         trlat, trlon,                 // r/o
	 lat, lon
  FROM   index, hdr, sat, rtovs
  WHERE	 (obstype = $satem)
    AND  ((obschar.codetype = $rtovs)
    OR    (obschar.codetype = $tovs))
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
