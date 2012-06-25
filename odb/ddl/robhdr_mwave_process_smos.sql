//
//-- ODB/SQL file 'robhdr_mwave_process_smos.sql'
//

READONLY; // .. except where  UPDATED qualifier was found

SET $hdr_min = 999;   // changed in the call to GETDB
SET $hdr_max = 0;     // changed in the call to GETDB
SET $all     = -1;

CREATE VIEW robhdr_mwave_process_smos AS
  SELECT seqno,                         // MDBONM (must be the first index; used to build MLNKH2B)
         lat,                           // MDBLAT
         lon,                           // MDBLON
         gp_dist UPDATED,               // MDB_GP_DIST hdr
  FROM   timeslot_index, index, hdr, smos
  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 400 AND obstype == 7 and polarisation == $all 

