//
//-- ODB/SQL file 'getsatid.sql'
//
//   Last updated:  11-Oct-2000
//

CREATE VIEW getsatid AS
     SELECT satid@sat, obschar, sensor
   UNIQUEBY satid@sat, obschar.codetype, sensor
       FROM hdr, sat
      WHERE obstype = 7
    ORDERBY satid@sat, obschar, sensor

;
