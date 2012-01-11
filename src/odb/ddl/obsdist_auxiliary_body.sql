//
//-- ODB/SQL file 'obsdist_auxiliary_body.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW obsdist_auxiliary_body AS
  SELECT distribid, seqno, "*@auxiliary_body"
    FROM hdr, auxiliary, auxiliary_body, body
    WHERE (obstype = $obstype OR $obstype = -1 )
     AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND 1 <= distribid
     AND distribtype = 1
     AND  auxiliary_body.len > 0
     AND  auxiliary_body.len == body.len
     AND paral($pe, distribid)
;
