//
//-- ODB/SQL file 'reini_hdr.sql'
//
//   Last updated:  19-Jan-2000
//


CREATE VIEW reini_hdr AS
  SELECT body.len,                     // r/o
	 status,                       // updated
	 event1,                       // updated
	 blacklist,                    // updated
  FROM   hdr
;
