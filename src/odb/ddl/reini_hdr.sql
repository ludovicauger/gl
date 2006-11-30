//
//-- ODB/SQL file 'reini_hdr.sql'
//
//   Last updated:  17-May-2001
//

CREATE VIEW reini_hdr AS
  SELECT body.len  READONLY,           // r/o
	 status,                       // updated
	 event1,                       // updated
	 blacklist,                    // updated
  FROM   hdr
;
