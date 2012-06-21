//
//-- ODB/SQL file 'castor.sql'
//
//   Last updated:  07-09-2000
//

CREATE VIEW castor AS
  SELECT kset, abnob,                    // updated
	 body.len,                       // r/o
	 obstype, obschar, time, trlat,  // r/o
    FROM index, hdr
;
