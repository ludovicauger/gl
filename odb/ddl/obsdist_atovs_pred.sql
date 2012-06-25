//
//-- ODB/SQL file 'obsdist_atovs_pred.sql'
//
//   Created : 22 June 2009
//


READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

// Make sure the SQL applies only to rows where sat.len@hdr & atovs.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsdist_atovs_pred AS
  SELECT distribid, seqno, "*@atovs_pred"
    FROM hdr, sat, atovs, atovs_pred
   WHERE obstype = $satem
     AND codetype = $atovs
     AND (obstype = $obstype OR $obstype = -1)
     AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND atovs_pred.len > 0
     AND 1 <= distribid
     AND distribtype = 1
     AND paral($pe, distribid)
;
