//
//-- ODB/SQL file 'getlimbid.sql'
//
//   Last updated:  30-Jun-2005
//

READONLY;

CREATE VIEW getlimbid AS
     SELECT DISTINCT satid@sat, codetype, sensor
       FROM hdr, sat
      WHERE obstype = $limb
      ORDERBY satid@sat, codetype, sensor
;
