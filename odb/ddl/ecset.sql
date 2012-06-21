//
//-- ODB/SQL file 'ecset.sql'
//
//   Last updated:  07-Feb-2000
//

SET $tslot = -1;

CREATE VIEW ecset AS
  SELECT kset, abnob,                    // updated
	 body.len,                           // r/o
	 obstype, obschar, trlat             // r/o
//         seqno, lat, lon,                // r/o ; for printouts etc.
    FROM index, hdr
   WHERE ($tslot == -1 AND tslot > 0) OR (tslot == $tslot)
;
