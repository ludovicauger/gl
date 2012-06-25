//
//-- ODB/SQL file 'robhdr_mwave_update_smos.sql'
//

SET $hdr_min = 999;
SET $hdr_max = 0;
SET $all     =-1;

CREATE VIEW robhdr_mwave_update_smos AS
  SELECT seqno,                       // r/o MUST BE FIRST hdr
         report_status,               // MDBRST hdr
         report_event1,               // MDBREV1 hdr
         gp_number,                   // MDB_GP_NUMBER hdr
         incidence_angle,             // MDB_TB_ANG_SMOS
         report_tbflag@smos,          // MDB_TB_FLAG_SMOS smos
         tbvalue@smos,                // MDB_TB_SMOS smos

  FROM   timeslot_index, index, hdr, smos
  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 400 AND obstype == 7 AND polarisation == $all 
