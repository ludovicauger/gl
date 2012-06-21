//
//-- ODB/SQL file 'obsortca_index.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsortca_index AS
  SELECT "*@index"
    FROM index, hdr
   WHERE ($all = 1 OR status.active = 1)
    AND (obstype IN ($synop,$dribu,$temp,$pilot,$paob) ) AND (tslot = 4)
     AND  paral($pe, target)
;
