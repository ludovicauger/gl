//
//-- ODB/SQL file 'robhdr_gp_put_ssmi.sql'
//

SET $tslot = -1;

CREATE VIEW robhdr_gp_put_ssmi AS
  SELECT seqno,                      // r/o MUST BE FIRST hdr
         mapomm,                     // r/o MDB_MAPOMM_AT_INDEX index
         body.len,                   //
         status,            // MDBRST hdr
         event1,            // MDBREV1 hdr
         failure_1dvar,     // MDB1DFIN ssmi
         iterno_conv_1dvar, // MDB1DNIT ssmi
         surfpress_1@ssmi,        //     MDB1BPS  ssmi
         skintemp_1@ssmi,         //     MDB1BSTS ssmi
         u10m_1@ssmi,             //     MDB1BSUS ssmi
         u10m_2@ssmi,             //     
         v10m_1@ssmi,             //     MDB1BSVS ssmi
         v10m_2@ssmi,             //     
         prec_st_1@ssmi,      //     MDB_PREC_ST_AT_SSMI
         prec_cv_1@ssmi,      //     MDB_PREC_CV_AT_SSMI
         prec_st_2@ssmi,      //     MDB_PREC_ST_AT_SSMI
         prec_cv_2@ssmi,      //     MDB_PREC_CV_AT_SSMI

  FROM   timeslot_index, index, hdr, sat, ssmi
  WHERE  timeslot == $tslot AND  sensor == 6 AND codetype == 215 AND obstype == 7
;
