//
//-- ODB/SQL file 'getsatid.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

CREATE VIEW getsatid AS
     SELECT DISTINCT satid@sat, codetype, sensor
       FROM hdr, sat
      WHERE obstype = $satem
      ORDERBY satid@sat, codetype, sensor
;
