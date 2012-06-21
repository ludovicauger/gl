//
//-- ODB/SQL file 'update_hdr_3.sql'
//
//   Last updated:  18-Mar-2004
//

UPDATED;

CREATE VIEW update_hdr_3 AS
  SELECT seqno READONLY, // Must become first
	 numlev,
	 checksum
    FROM hdr
;
