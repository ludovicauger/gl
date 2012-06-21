//
//-- ODB/SQL file 'suobsaddr.sql'
//
//   Last updated:  05-Jul-2002
//

SET $tslot = -1;

READONLY;

CREATE VIEW suobsaddr AS
  SELECT seqno, // for debugging purposes only
         tslot, obstype, 
//       obschar, // for debugging purposes only
         codetype,       // for debugging purposes only
         insttype, // for debugging purposes only
         retrtype,  // for debugging purposes only
         areatype,       // for debugging purposes only
	 abnob UPDATED, 
	 mapomm UPDATED,
         codetype, // r/o
//       obschar.codetype, // r/o
    FROM index, hdr
   WHERE ($tslot == -1 AND tslot > 0) OR (tslot == $tslot)
 ORDERBY tslot, seqno
;
