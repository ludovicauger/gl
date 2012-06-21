//
//-- ODB/SQL file 'redun_robhdr_6.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW redun_robhdr_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
         obstype,                      // r/o
         obschar,                      // r/o
         status,                       // possibly updated (in ECMA)
         event1,                       // possibly updated (in ECMA)
         statid,                       // possibly updated (in ECMA)
         trlat,                        // r/o
         trlon,                        // r/o
	 lat, lon,
  FROM   index, hdr
  WHERE	 (obstype = $temp OR obstype = $pilot)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active = 1) AND (tslot = $tslot)
;
