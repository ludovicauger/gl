//
//-- ODB/SQL file 'a_rtovs_body.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_rtovs_body AS
  SELECT "*@rtovs_body"
  FROM   hdr, sat, rtovs, rtovs_body
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $satem
    AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
