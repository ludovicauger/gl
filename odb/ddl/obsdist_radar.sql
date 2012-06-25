//
//-- ODB/SQL file 'obsdist_radar.sql'
//
//  Created :  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

// Make sure the SQL applies only to rows where sat.len@hdr & radar.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsdist_radar AS
  SELECT distribid, seqno, "*@radar"
    FROM hdr, sat, radar
    WHERE obstype = $radar
      AND 1 <= distribid
      AND distribtype = 1
      AND (obstype = $obstype OR $obstype = -1 )
      AND (codetype = $codetype OR $codetype = -1)
      AND (sensor = $sensor OR $sensor = -1)
      AND paral($pe, distribid)
;
