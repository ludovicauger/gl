//
//-- ODB/SQL file 'obsort_radar_station.sql'
//
//   Last updated:  14-Dec-2004
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_radar_station AS
  SELECT target, "*@radar_station"
    FROM index, hdr, sat, radar_station
   WHERE obstype = $radar
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
