//
//-- ODB/SQL file 'suobarea.sql'
//
//   Last updated:  17-May-2001
//

SET $tslot = -1;

CREATE VIEW suobarea AS
//SELECT obschar,                  // updated
  SELECT codetype,                // updated
         insttype,          // updated
         retrtype,           // updated
         areatype,                // updated
	 obstype  READONLY             // updated
    FROM index, hdr
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
         AND (obstype /= $satem) AND (obstype /= $satob)
;
