//
//-- ODB/SQL file 'obsdist_surfemiss_body.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW obsdist_surfemiss_body AS
  SELECT distribid, seqno, "*@surfemiss_body"
    FROM hdr, sat, radiance, surfemiss, surfemiss_body, body
   WHERE obstype = $satem
     AND codetype = $ssmi
      AND (obstype = $obstype OR $obstype = -1 )
     AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND 1 <= distribid
     AND distribtype = 1
     AND surfemiss_body.len > 0
     AND surfemiss_body.len == body.len
     AND paral($pe, distribid)
;
