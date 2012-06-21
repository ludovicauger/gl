//
//-- ODB/SQL file 'screen_robhdr_2.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

CREATE VIEW screen_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         obschar,                      // r/o
         status  UPDATED,                       // possibly updated (in ECMA)
         event1  UPDATED,                       // possibly updated (in ECMA)
         event2  UPDATED,                       // possibly updated (in ECMA)
  FROM   index, hdr
;
