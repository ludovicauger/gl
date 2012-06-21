//
//-- ODB/SQL file 'obs_boxes.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
SET $obstype = 0;

CREATE VIEW obs_boxes AS
  SELECT tslot, obstype
    FROM index, hdr
;
