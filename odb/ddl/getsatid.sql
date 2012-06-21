//
//-- ODB/SQL file 'getsatid.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

CREATE VIEW getsatid AS
     SELECT satid@sat, obschar, sensor
   UNIQUEBY satid@sat, obschar.codetype, sensor
       FROM hdr, sat
      WHERE obstype = $satem
    ORDERBY satid@sat, obschar, sensor
;
