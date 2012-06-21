//
//-- ODB/SQL file 'suobarea_satob.sql'
//
//   Last updated:  17-May-2001
//

SET $tslot = -1;

CREATE VIEW suobarea_satob AS
//SELECT obschar,                      // updated
  SELECT codetype,                    // updated
         insttype,              // updated
         retrtype,               // updated
         areatype,                    // updated
	 obstype READONLY, satid@sat READONLY, comp_method READONLY  // r/o
    FROM index, hdr, sat, satob
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
         AND (obstype = $satob)
;
