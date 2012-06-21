//
//-- ODB/SQL file 'robhdr_mwave_put_screen_ssmi.sql'
//

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robhdr_mwave_put_screen_ssmi AS
  SELECT seqno,                      // r/o MUST BE FIRST hdr
         mapomm,                     // r/o MDB_MAPOMM_AT_INDEX index
         lat,                        // MDBTLA
         lon,                        // MDBTLO
         status,                     // MDBRST hdr
         event1,                     // MDBREV1 hdr
         tbflag,                     // MDBTB_FLAG hdr
         tb_dist,                    // MDB_TB_DIST hdr
	 tbdiag[1:$NUMRAINTBDIAG],   // MDB_TB_DIAG hdr
	 tbgnorm,                    // MDB_TB_GNORM hdr
         satid@sat,                  // MDB_satid_AT_hdr
  FROM   timeslot_index, index, hdr, sat, ssmi
  WHERE  (timeslot BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 AND (sensor == 6 OR sensor == 10 OR sensor == 9 OR sensor == 17)
;
