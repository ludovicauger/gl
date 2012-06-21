//
//-- ODB/SQL file 'decis_robhdr_4.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // .. except those marked with  UPDATED

SET $kset = -1;
SET $tslot = -1;

CREATE VIEW decis_robhdr_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
         event1  UPDATED,event2  UPDATED,                // possibly updated (in ECMA)
         status  UPDATED,                       // possibly updated (in ECMA)
         obschar  UPDATED,                      // possibly updated (in ECMA)
         cellno,                       // r/o
         prodflag,                     // r/o
         track,                        // r/o
         lat, lon,
  FROM   index, hdr, sat, scatt
  WHERE	 (obstype = $scatt)
    AND  (kset = $kset OR $kset = -1)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//WHERE	 (status.active = 1) AND (kset = $kset) AND (tslot = $tslot)
;
