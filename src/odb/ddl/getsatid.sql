//
//-- ODB/SQL file 'getsatid.sql'
//
//   Last updated:  30-Jun-2005
//

READONLY;

CREATE VIEW getsatid AS
     SELECT DISTINCT satid@sat, codetype, retrtype, sensor
       FROM hdr, sat
      WHERE obstype = $satem
      ORDERBY satid@sat, codetype, retrtype, sensor
;
