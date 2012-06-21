//
//-- ODB/SQL file 'reini_body.sql'
//
//   Last updated:  19-Jan-2000
//


CREATE VIEW reini_body AS
  SELECT status@body,                       // updated
	 event1@body,                       // updated
	 blacklist@body,                    // updated
	 anflag@body,                       // updated
  FROM   hdr, body
;
