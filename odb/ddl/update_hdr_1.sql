//
//-- ODB/SQL file 'update_hdr_1.sql'
//
//   Last updated:  07-May-2002
//

UPDATED;

CREATE VIEW update_hdr_1 AS
  SELECT seqno,         // updated (possibly)
	 obstype,       // updated
	 obschar,       // updated
         body READONLY,          // r/o (offset + length)
         update[1:$NMXUPD], // updated (offset + length)
	 subtype READONLY, 	// r/o
	 bufrtype READONLY, 	// r/o
	 station_type READONLY, // r/o
    FROM hdr
ORDER BY bufrtype, subtype, station_type
;
