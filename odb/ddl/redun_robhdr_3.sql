//
//-- ODB/SQL file 'redun_robhdr_3.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robhdr_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         event1  UPDATED,                       // possibly updated (in ECMA)
         status  UPDATED,                       // possibly updated (in ECMA)
         trlat, trlon,                 // r/o
	 lat, lon,
         statid,                       // r/o
  FROM   index, hdr
  WHERE	 (obstype = $synop)
    AND  (obschar.codetype = 21
    OR    obschar.codetype = 22
    OR    obschar.codetype = 23
    OR    obschar.codetype = 24)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
