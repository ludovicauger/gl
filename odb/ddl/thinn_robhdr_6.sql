//
//-- ODB/SQL file 'thinn_robhdr_6.sql'
//
//   Last updated:  17-Dec-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW thinn_robhdr_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         status  UPDATED,                       // possibly updated (in ECMA)
         event1  UPDATED,                       // possibly updated (in ECMA)
         trlat, trlon,                 // r/o
	 lat, lon
  FROM   index, hdr
  WHERE	 (obstype = $scatt)
    AND  (obschar.codetype =  122)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
