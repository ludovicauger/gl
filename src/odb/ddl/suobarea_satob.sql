//
//-- ODB/SQL file 'suobarea_satob.sql'
//
//   Last updated:  08-Feb-2005
//

SET $tslot = -1;

READONLY;

CREATE VIEW suobarea_satob AS
  SELECT codetype,
         insttype,
         retrtype,
         areatype UPDATED,
	 obstype, 
         ident, // alias to satid@sat
         comp_method@satob,
         satname[1:4] UPDATED,
    FROM timeslot_index, index, hdr, sat, satob
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
         AND (obstype = $satob)
;
