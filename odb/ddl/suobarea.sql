//
//-- ODB/SQL file 'suobarea.sql'
//
//   Last updated:  08-Feb-2005
//

SET $tslot = -1;

READONLY;

CREATE VIEW suobarea AS
  SELECT codetype,
         insttype,
         retrtype,
         areatype UPDATED,
	 obstype,
	 satname[1:4] UPDATED,
    FROM timeslot_index, index, hdr
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
         AND (obstype /= $satem) AND (obstype /= $satob) AND (obstype /= $limb)
;
