//
//-- ODB/SQL file 'suobarea.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
SET $obstype = 0;

CREATE VIEW suobarea AS
  SELECT obschar,                      // updated
	 obstype                           // r/o
    FROM index, hdr
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
         AND (obstype /= $satem) AND (obstype /= $satob)
;
