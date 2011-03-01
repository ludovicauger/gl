//
//-- ODB/SQL file 'obsdist_atovs.sql'
//
//   Created:  22-Jun-2009
//


READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

// Make sure the SQL applies only to rows where sat.len@hdr & atovs.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsdist_atovs AS
  SELECT distribid, seqno, "*@atovs"
    FROM hdr, sat, atovs
   WHERE obstype = $satem
     AND codetype = $atovs
     AND (obstype = $obstype OR $obstype = -1)
     AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND 1 <= distribid
     AND distribtype = 1 // only data to be distributed on model grid
     AND paral($pe, distribid)
;
