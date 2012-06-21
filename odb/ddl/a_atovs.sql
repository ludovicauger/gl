//
//-- ODB/SQL file 'a_atovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_atovs AS
  SELECT "*@atovs"
  FROM   hdr, sat, atovs
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $satem 
    AND obschar.codetype = $atovs
;
