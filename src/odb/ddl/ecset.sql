//
//-- ODB/SQL file 'ecset.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

READONLY;

CREATE VIEW ecset AS
  SELECT seqno, // seqno for debugging purposes only
         tslot,
	 obstype, codetype, insttype, retrtype, areatype,
         trlat,
// get abnob & mapomm for debugging purposes only
	 abnob, mapomm,
	 body.len,
         kset UPDATED,       // updated
    FROM timeslot_index, index, hdr
   WHERE ($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot)
  ORDERBY tslot, seqno
;
