//
//-- ODB/SQL file 'obsdist_reo3_body.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW obsdist_reo3_body AS
  SELECT distribid, seqno, "*@reo3_body"
    FROM hdr, sat, reo3, reo3_body, body
   WHERE obstype = $satem
     AND (codetype = $reo3)
      AND (obstype = $obstype OR $obstype = -1 )
      AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND 1 <= distribid
     AND distribtype = 1
     AND  reo3_body.len > 0
     AND  reo3_body.len == body.len
     AND paral($pe, distribid)
;
