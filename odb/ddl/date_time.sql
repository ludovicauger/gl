//
//-- ODB/SQL file 'date_time.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW date_time AS
  SELECT date, time  // All r/o
    FROM hdr
;
