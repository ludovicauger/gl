//
//-- ODB/SQL file 'obsdist_surfemiss.sql'
//
//   Created:  22-Apr-2010
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

// Make sure the SQL applies only to rows where sat.len@hdr & surfemiss.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsdist_surfemiss AS
  SELECT distribid, seqno, "*@surfemiss"
    FROM hdr, sat, radiance, surfemiss
    WHERE obstype = $satem
      AND codetype = $ssmi
      AND (obstype = $obstype OR $obstype = -1 )
     AND (codetype = $codetype OR $codetype = -1)
      AND (sensor = $sensor OR $sensor = -1)
      AND surfemiss.len > 0
      AND 1 <= distribid
      AND distribtype = 1
     AND paral($pe, distribid)
;
