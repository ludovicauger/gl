//
//-- ODB/SQL file 'screen_robhdr_2.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
SET $obstype = 0;

CREATE VIEW screen_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         obschar,                      // r/o
         status,                       // possibly updated (in ECMA)
         event1,                       // possibly updated (in ECMA)
         event2,                       // possibly updated (in ECMA)
  FROM   index, hdr
//WHERE  (tslot = $tslot)
;
