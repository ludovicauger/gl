//
//-- ODB/SQL file 'suobsaddr.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

READONLY;

CREATE VIEW suobsaddr AS
  SELECT seqno, // for debugging purposes only
         tslot, obstype, 
         codetype,       // for debugging purposes only
         insttype, // for debugging purposes only
         retrtype,  // for debugging purposes only
         areatype,       // for debugging purposes only
	 abnob UPDATED, 
	 mapomm UPDATED,
         codetype, // r/o
    FROM timeslot_index, index, hdr
   WHERE ($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot)
 ORDERBY tslot, seqno
;
