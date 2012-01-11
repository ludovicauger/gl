//
//-- ODB/SQL file 'obsdist_scatt_body.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW obsdist_scatt_body AS
  SELECT distribid, seqno, "*@scatt_body"
    FROM hdr, sat, scatt, scatt_body, body
    WHERE obstype = $scatt
     AND 1 <= distribid
      AND (obstype = $obstype OR $obstype = -1 )
     AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND  distribtype = 1
     AND  scatt_body.len > 0
     AND  scatt_body.len == body.len
     AND paral($pe, distribid)

;
