//
//-- ODB/SQL file 'obsort_satem.sql'
//
//   Last updated:  11-Dec-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_satem AS
  SELECT target, "*@satem"
    FROM index, hdr, sat, satem
   WHERE obstype = $satem
     AND (obschar.codetype = $satem500 OR obschar.codetype = $satem250)
     AND ($all = 1 OR status.active = 1)
     AND  paral($pe, target)
;
