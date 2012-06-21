//
//-- ODB/SQL file 'a_satob.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_satob AS
  SELECT "*@satob"
  FROM   hdr, sat, satob
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $satob
;
