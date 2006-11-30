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
         codetype UPDATED,            // possibly updated
         insttype UPDATED,      // possibly updated
         retrtype UPDATED,       // possibly updated
         areatype UPDATED,            // possibly updated
         event1  UPDATED,              // possibly updated
         status  UPDATED,              // possibly updated
         stalt  UPDATED,               // possibly updated
         statid,                       // r/o
         lat,lon,                      // r/o
         anemoht,                      // r/o
         modoro,                       // r/o
	 radcurv,                      // r/o
  FROM   index, hdr
  WHERE	 kset = $kset
;
