//
//-- ODB/SQL file 'obsdist_auxiliary.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW obsdist_auxiliary AS
  SELECT distribid, seqno, "*@auxiliary"
    FROM hdr, auxiliary
    WHERE (obstype = $obstype OR $obstype = -1 )
     AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND obstype = $satem
     AND codetype = $ssmi
     AND 1 <= distribid
     AND auxiliary.len > 0
     AND distribtype = 1
     AND paral($pe, distribid)
;
