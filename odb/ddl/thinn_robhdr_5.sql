//
//-- ODB/SQL file 'thinn_robhdr_5.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW thinn_robhdr_5 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         QI_1@satob,                   // r/o
         comp_method,                  // r/o
         dataproc,                     // r/o
         trlat, trlon,                 // r/o
	 lat, lon
  FROM   index, hdr, sat, satob
  WHERE	 (obstype = $satob)
    AND  (obschar.codetype =  90)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
