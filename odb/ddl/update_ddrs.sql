//
//-- ODB/SQL file 'update_ddrs.sql'
//
//   Last updated:  26-Jan-2000
//

SET $obstype = 0;
SET $all = 1;
SET $pe = 0;

CREATE VIEW update_ddrs AS
     SELECT obstype, obschar, body.len  // All r/o
       FROM hdr
;
