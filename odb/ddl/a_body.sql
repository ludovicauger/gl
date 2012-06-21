//
//-- ODB/SQL file 'a_body.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_body AS
  SELECT "*@body"
  FROM   hdr, body
  WHERE	 $hdr_min <= #hdr <= $hdr_max
;
