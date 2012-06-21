//
//-- ODB/SQL file 'decis_robhdr_2.sql'
//
//   Last updated:  24-May-2000
//

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW decis_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         obschar,                      // r/o
	     date,                         // r/o
	     time,                         // r/o
         event1,                       // possibly updated (in ECMA)
         status,                       // possibly updated (in ECMA)
         rdbflag,                      // r/o
         sensor,                       // r/o
         stalt,                        // possibly updated (in ECMA)
         lat, lon,                     // r/o
         trlat, trlon,                 // r/o
         modoro,                       // possibly updated (in ECMA)
         statid,                       // r/o
  FROM   index, hdr
  WHERE	 (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
