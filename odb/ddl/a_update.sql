//
//-- ODB/SQL file 'a_update.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_update AS
  SELECT "*@update"
  FROM   hdr, update
  WHERE	 $hdr_min <= #hdr <= $hdr_max
;
