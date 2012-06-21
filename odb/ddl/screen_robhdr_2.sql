//
//-- ODB/SQL file 'screen_robhdr_2.sql'
//
//   Last updated:  11-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW screen_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
         obstype,                      // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         event2  UPDATED,              // possibly updated (in ECMA)
         numactiveb UPDATED,
  FROM   index, hdr
  WHERE  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
