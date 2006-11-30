//
//-- ODB/SQL file 'suobarea_sat.sql'
//
//   Last updated:  08-Feb-2005
//

SET $tslot = -1;

READONLY;

CREATE VIEW suobarea_sat AS
  SELECT codetype,
         insttype,
         retrtype,
         areatype UPDATED,
	 obstype, 
         ident, // alias to satid@sat
         sensor,
         satname[1:4] UPDATED,
    FROM timeslot_index, index, hdr
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
         AND (obstype = $satem)
;
