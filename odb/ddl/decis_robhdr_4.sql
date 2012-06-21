//
//-- ODB/SQL file 'decis_robhdr_4.sql'
//
//   Last updated:  24-May-2000
//

SET $kset = -1;
SET $tslot = -1;

CREATE VIEW decis_robhdr_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
         event1,event2,                // possibly updated (in ECMA)
         status,                       // possibly updated (in ECMA)
         obschar,                      // possibly updated (in ECMA)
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
