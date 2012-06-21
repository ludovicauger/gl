//
//-- ODB/SQL file 'getlimbid.sql'
//
//   Last updated:  22-Nov-2004
//

READONLY;

CREATE VIEW getlimbid AS
     SELECT satid@sat, codetype, sensor
   UNIQUEBY satid@sat, codetype, sensor
       FROM hdr, sat
      WHERE obstype = $limb
      ORDERBY satid@sat, codetype, sensor
;
