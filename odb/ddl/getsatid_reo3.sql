//
//-- ODB/SQL file 'getsatid_reo3.sql'
//
//   Last updated:  20-Feb-2009
//

READONLY;

CREATE VIEW getsatid_reo3 AS
     SELECT DISTINCT satid@sat, product_type@reo3, retrtype, sensor
       FROM hdr, sat, reo3
      WHERE codetype = $reo3
      ORDERBY satid@sat, product_type@reo3, retrtype, sensor
;
