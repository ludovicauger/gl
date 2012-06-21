//
//-- ODB/SQL file 'sufger_robhdr_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW sufger_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         obschar,                      // r/o
	     sensor,                       // r/o
         lat, lon,                     // r/o
         trlat, trlon,                 // r/o
  FROM   index, hdr
  WHERE	 (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
