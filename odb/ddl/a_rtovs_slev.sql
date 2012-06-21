//
//-- ODB/SQL file 'a_rtovs_slev.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_rtovs_slev AS
  SELECT "*@rtovs_slev"
  FROM   hdr, sat, rtovs, rtovs_slev
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $satem
    AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
