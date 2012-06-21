//
//-- ODB/SQL file 'obsort_hdr2body.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_hdr2body AS
  SELECT target, seqno
    FROM index, hdr, body
   WHERE ($all = 1 OR status.active@hdr = 1)
     AND ($all = 1 OR status.active@body = 1)
     AND  paral($pe, target)
;
