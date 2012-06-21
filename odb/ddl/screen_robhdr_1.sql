//
//-- ODB/SQL file 'screen_robhdr_1.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // For printing statistics only

SET $tslot = -1;

CREATE VIEW screen_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         status,                       // r/o
         event1,                       // r/o
         lat, lon,                     // r/o
  FROM   index, hdr
  WHERE  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
