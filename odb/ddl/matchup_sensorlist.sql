//
//-- ODB/SQL file 'matchup_sensorlist.sql'
//
//   Last updated:  28-Feb-2003
//

READONLY;

SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW matchup_sensorlist AS
  SELECT DISTINCT tslot, sensor
    FROM poolmask
   WHERE ($obstype  == -1 OR obstype  == $obstype)
     AND ($codetype == -1 OR codetype == $codetype)
     AND abs(sensor) <> $mdi
 SORT BY tslot, sensor
;
