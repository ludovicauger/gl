//
//-- ODB/SQL file 'robhdr_screen.sql'
//
//   Last updated:  17-Jan-2001
//

READONLY; // All read/only except selected columns marked with  UPDATED

SET $kset = 0;

CREATE VIEW robhdr_screen AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
         abnob, mapomm,                       // r/o
         obstype,                      // r/o
         date, time,                   // r/o
         sensor,                       // r/o
         obschar  UPDATED, event1  UPDATED, status  UPDATED,      // possibly updated
         stalt  UPDATED,                        // possibly updated
         statid,                       // r/o
         lat,lon,                      // r/o
         anemoht,                      // r/o
  FROM   index, hdr
  WHERE	 kset = $kset
;
