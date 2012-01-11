//
//-- ODB/SQL file 'obsdist_hdr2auxiliary_body.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW obsdist_hdr2auxiliary_body AS
  SELECT distribid, seqno
    FROM hdr, auxiliary, body, auxiliary_body
       WHERE 1 <= distribid
       AND distribtype = 1
       AND (obstype = $obstype OR $obstype = -1)
       AND (codetype = $codetype OR $codetype = -1)
       AND (sensor = $sensor OR $sensor = -1)
       AND paral($pe, distribid)
;
