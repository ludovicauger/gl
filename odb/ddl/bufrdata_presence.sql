//
//-- ODB/SQL file 'bufrdata_presence.sql'
//
//   Last updated:  20-Sep-2001
//

CREATE VIEW bufrdata_presence AS
  SELECT bufr.len READONLY, // r/o
    FROM hdr
   WHERE #hdr = 1  // Interested only in the very first entry
;
