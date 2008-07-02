//
//-- ODB/SQL file 'robhdr_mwave_get_ssmi.sql'
//

READONLY; // .. except where  UPDATED qualifier was found

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robhdr_mwave_get_ssmi AS
  SELECT seqno,                         // MDBONM (must be the first index; used to build MLNKH2B)
         lat,                           // MDBTLA
         lon,                           // MDBTLO
         tbflag,                        // MDBTB_FLAG hdr
	 tbdiag[1:$NUMRAINTBDIAG],      // MDB_TB_DIAG hdr
	 tbgnorm,                       // MDB_TB_GNORM hdr
         tb_dist UPDATED,               // MDB_TB_DIST hdr
         satid@sat,                     // MDB_satid_AT_hdr
         zenith@ssmi,                   // MDBZAN (satellite zenith  angle in degrees)
  FROM   timeslot_index, index, hdr, sat, ssmi
  WHERE  (timeslot BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 AND (sensor == 6 OR sensor == 10 OR sensor == 9 OR sensor == 17)
;

