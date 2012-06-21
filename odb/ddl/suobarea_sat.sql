//
//-- ODB/SQL file 'suobarea_sat.sql'
//
//   Last updated:  17-May-2001
//

SET $tslot = -1;

CREATE VIEW suobarea_sat AS
//SELECT obschar,                      // updated
  SELECT codetype,                    // updated
         insttype,              // updated
         retrtype,               // updated
         areatype,                    // updated
	 obstype READONLY, satid@sat READONLY, sensor READONLY  // r/o
    FROM index, hdr, sat
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
         AND (obstype = $satem)
;
