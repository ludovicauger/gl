//
//-- ODB/SQL file 'robhdr_gp_put_ssmi.sql'
//

SET $tslot = -1;

CREATE VIEW robhdr_gp_put_ssmi AS
  SELECT seqno,                     // r/o MUST BE FIRST hdr
         mapomm,                    // r/o MDB_MAPOMM_AT_INDEX index
         body.len,                  //
         status,                    // MDBRST hdr
         event1,                    // MDBREV1 hdr
         failure_1dvar,             // MDB1DFIN ssmi
         iterno_conv_1dvar,         // MDB1DNIT ssmi
         simno_conv_1dvar,          // MDB1DNIS ssmi
         epsg_1dvar@ssmi,           // MDB1DEPS ssmi
         minim_status_1dvar@ssmi,   // MDB1DFIM ssmi
         surfpress_1@ssmi,          // MDB1BPS  ssmi
         skintemp_1@ssmi,           // MDB1BSTS ssmi
         u10m_1@ssmi,               // MDB1BSUS ssmi
         u10m_2@ssmi,               //     
         v10m_1@ssmi,               // MDB1BSVS ssmi
         v10m_2@ssmi,               //     
         prec_st_1@ssmi,            // MDB_PREC_ST_AT_SSMI
         prec_cv_1@ssmi,            // MDB_PREC_CV_AT_SSMI
         prec_st_2@ssmi,            // MDB_PREC_ST_AT_SSMI
         prec_cv_2@ssmi,            // MDB_PREC_CV_AT_SSMI
         cost@ssmi,                 // MDB1D_COST
         sfc_rain_3d_fg@ssmi,       // MDB1D_SFC_RAIN_3D_FG
         sfc_snow_3d_fg@ssmi,       // MDB1D_SFC_SNOW_3D_FG
         sfc_rain_3d_an@ssmi,       // MDB1D_SFC_RAIN_3D_AN
         sfc_snow_3d_an@ssmi,       // MDB1D_SFC_SNOW_3D_AN
         rwp_1@ssmi,                // MDB1D_RWP / SWP/ CWP / IWP
         swp_1@ssmi,
         cwp_1@ssmi,
         iwp_1@ssmi,
         rwp_2@ssmi,
         swp_2@ssmi,
         cwp_2@ssmi,
         iwp_2@ssmi,
         rwp_3@ssmi,
         swp_3@ssmi,
         cwp_3@ssmi,
         iwp_3@ssmi,
         rwp_4@ssmi,
         swp_4@ssmi,
         cwp_4@ssmi,
         iwp_4@ssmi,

  FROM   timeslot_index, index, hdr, sat, ssmi
  WHERE  timeslot == $tslot AND obstype == 7 AND codetype == 215 AND (sensor == 6 OR sensor == 9 OR sensor == 10 OR sensor == 17)
;
