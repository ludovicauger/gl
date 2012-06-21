//
//-- ODB/SQL file 'a_scatt_body.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_scatt_body AS
  SELECT "*@scatt_body"
  FROM   hdr, sat, scatt, scatt_body
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $scatt
;
