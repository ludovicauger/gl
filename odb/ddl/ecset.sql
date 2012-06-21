//
//-- ODB/SQL file 'ecset.sql'
//
//   Last updated:  05-Jul-2002
//

SET $tslot = -1;

READONLY;

CREATE VIEW ecset AS
  SELECT seqno, // seqno for debugging purposes only
         tslot,
//   obstype, obschar,
	 obstype, codetype, insttype, retrtype, areatype,
     trlat,
// get abnob & mapomm for debugging purposes only
	 abnob, mapomm,
	 body.len,
         kset UPDATED,       // updated
    FROM index, hdr
   WHERE ($tslot == -1 AND tslot > 0) OR (tslot == $tslot)
  ORDERBY tslot, seqno
;
