//
//-- ODB/SQL file 'suobarea_sat.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
SET $obstype = 0;

CREATE VIEW suobarea_sat AS
  SELECT obschar,                      // updated
	 obstype, satid@sat, sensor        // r/o
    FROM index, hdr, sat
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
         AND (obstype = $satem)
;
