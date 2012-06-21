//
//-- ODB/SQL file 'redun_robhdr_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW redun_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         event1,                       // possibly updated (in ECMA)
         status,                       // possibly updated (in ECMA)
         trlat, trlon,                 // r/o
         lat, lon,                     // r/o
         statid,                       // r/o
  FROM   index, hdr
  WHERE	 ((obstype = $synop
    AND   (obschar.codetype = 11
    OR     obschar.codetype = 14
    OR     obschar.codetype = 15))
    OR    obstype = $paob)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
