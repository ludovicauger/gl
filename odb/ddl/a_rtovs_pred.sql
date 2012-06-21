//
//-- ODB/SQL file 'a_rtovs_pred.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_rtovs_pred AS
  SELECT "*@rtovs_pred"
  FROM   hdr, sat, rtovs, rtovs_pred
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $satem
    AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
