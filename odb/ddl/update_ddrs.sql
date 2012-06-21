//
//-- ODB/SQL file 'update_ddrs.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

CREATE VIEW update_ddrs AS
     SELECT obstype,          // r/o
//          obschar,          // r/o
            codetype,        // r/o
            insttype,  // r/o
            retrtype,   // r/o
            areatype,        // r/o
            body.len          // r/o
       FROM hdr
;
