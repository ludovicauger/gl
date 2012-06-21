//
//-- ODB/SQL file 'screen_robhdr_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW screen_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         status,                       // possibly updated (in ECMA)
         event1,                       // possibly updated (in ECMA)
         lat, lon,                     // r/o
  FROM   index, hdr
  WHERE  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
