//
//-- ODB/SQL file 'a_reo3.sql'
//
//   Last updated:  24-May-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_reo3 AS
  SELECT "*@reo3"
  FROM   hdr, sat, reo3
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $satem
    AND obschar.codetype = $reo3
;
