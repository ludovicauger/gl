//
//-- ODB/SQL file 'robody_smos_get_tb.sql'
//

READONLY;

SET $hdr_min = 999;
SET $hdr_max = 0;
SET $all     = -1;

CREATE VIEW robody_mwave_process_smos AS

  SELECT seqno,          // MDBONM (used to build MLNKH2B)
         obsvalue,       // MDBVAR
         incidence_angle // MDB_TB_ANG_SMOS

  FROM   timeslot_index, index, hdr, body, smos
  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 400 AND obstype == 7 AND varno == 190 AND polarisation == $all
