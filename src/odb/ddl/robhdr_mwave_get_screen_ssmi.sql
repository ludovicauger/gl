//
//-- ODB/SQL file 'robhdr_mwave_get_screen_ssmi.sql'
//

READONLY; // .. except where  UPDATED qualifier was found

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robhdr_mwave_get_screen_ssmi AS
  SELECT seqno,                  // MDBONM (must be the first index; used to build MLNKH2B)
         lat,                    // MDBTLA
         lon,                    // MDBTLO
         tbflag,                 // MDBTB_FLAG hdr
         tb_dist UPDATED,        // MDB_TB_DIST hdr
         satid,                  // MDB_satid_AT_hdr
         scanpos@ssmi,           // MDBPNAS
  FROM   timeslot_index, index, hdr, sat, ssmi
  WHERE  (timeslot BETWEEN $hdr_min AND $hdr_max) AND  sensor == 6 AND codetype == 215 AND obstype == 7 
;

