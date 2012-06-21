//
//-- ODB/SQL file 'suobarea_satob.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
SET $obstype = 0;

CREATE VIEW suobarea_satob AS
  SELECT obschar,                      // updated
	 obstype, satid@sat, comp_method        // r/o
    FROM index, hdr, sat, satob
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
         AND (obstype = $satob)
;
