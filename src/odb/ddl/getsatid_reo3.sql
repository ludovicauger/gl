//
//-- ODB/SQL file 'getsatid_reo3.sql'
//
//   Last updated:  20-Feb-2009
//

READONLY;

CREATE VIEW getsatid_reo3 AS
     SELECT DISTINCT satellite_identifier@sat, product_type@reo3, retrtype, sensor, varno
       FROM hdr, sat, reo3, body
      WHERE codetype = $reo3
      ORDERBY satellite_identifier@sat, product_type@reo3, retrtype, sensor, varno
;
