//
//-- ODB/SQL file 'update_ddrs.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

CREATE VIEW update_ddrs AS
     SELECT obstype, obschar, body.len  // All r/o
       FROM hdr
;
