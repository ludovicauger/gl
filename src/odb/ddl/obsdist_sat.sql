//
//-- ODB/SQL file 'obsdist_sat.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW obsdist_sat AS
  SELECT distribid, seqno, "*@sat"
    FROM hdr, sat
     WHERE  sat.len == 1
     AND 1 <= distribid
     AND  distribtype = 1
     AND (obstype = $obstype OR $obstype = -1)
     AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND paral($pe, distribid)
;
