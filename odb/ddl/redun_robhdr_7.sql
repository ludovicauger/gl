//
//-- ODB/SQL file 'redun_robhdr_7.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robhdr_7 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
         obstype,                      // r/o
         status  UPDATED,                       // possibly updated (in ECMA)
         statid,                       // r/o
         lat, lon,                     // r/o
         trlat, trlon,                 // r/o
  FROM   index, hdr
  WHERE	 (obstype = $temp OR obstype = $synop)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
