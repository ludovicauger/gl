//
//-- ODB/SQL file 'a_errstat.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_errstat AS
  SELECT "*@errstat"
  FROM   hdr, errstat
  WHERE	 $hdr_min <= #hdr <= $hdr_max
;
