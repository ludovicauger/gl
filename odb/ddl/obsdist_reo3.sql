//
//-- ODB/SQL file 'obsdist_reo3.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

// Make sure the SQL applies only to rows where sat.len@hdr & reo3.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsdist_reo3 AS
  SELECT distribid, seqno, "*@reo3"
    FROM hdr, sat, reo3
    WHERE obstype = $satem
      AND (codetype = $reo3)
      AND (obstype = $obstype OR $obstype = -1 )
      AND (codetype = $codetype OR $codetype = -1)
      AND (sensor = $sensor OR $sensor = -1)
      AND 1 <= distribid
      AND distribtype = 1
      AND paral($pe, distribid)
;
