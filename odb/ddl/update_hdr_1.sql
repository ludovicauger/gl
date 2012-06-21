//
//-- ODB/SQL file 'update_hdr_1.sql'
//
//   Last updated:  30-Sep-2003
//

UPDATED;

CREATE VIEW update_hdr_1 AS
  SELECT seqno,             // updated (possibly)
	 obstype,               // updated
//   obschar,               // updated
     codetype,             // updated
     insttype,       // updated
     retrtype,        // updated
     areatype,             // updated
     body READONLY,         // r/o (offset + length)
     update[1:$NMXUPD],     // updated (offset + length)
	 subtype READONLY, 	    // r/o
	 errstat, // updated
	 bufrtype READONLY, 	// r/o
	 station_type READONLY, // r/o
    FROM hdr
ORDER BY bufrtype, subtype, station_type
;
