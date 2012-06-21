//
//-- ODB/SQL file 'robhdr_screen.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;

CREATE VIEW robhdr_screen AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         abnob,                        // r/o
         obstype,                      // r/o
         date, time,                   // r/o
         sensor,                       // r/o
         obschar, event1, status,      // possibly updated
         stalt,                        // possibly updated
         statid,                       // r/o
         lat,lon,                      // r/o
         anemoht,                      // r/o
  FROM   index, hdr
  WHERE	 kset = $kset
;
