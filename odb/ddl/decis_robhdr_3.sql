//
//-- ODB/SQL file 'decis_robhdr_3.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW decis_robhdr_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         obschar,                      // r/o
         status,                       // possibly updated (in ECMA)
         statid,                       // r/o
         trlat, trlon,                 // r/o
         lat, lon,                     // r/o
  FROM   index, hdr
  WHERE	 (obstype = $airep)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//WHERE	 (obstype = $airep) AND (status.active = 1) AND (tslot = $tslot)
;
