//
//-- ODB/SQL file 'robody_gp_put_ssmi.sql'
//

SET $tslot = -1;

CREATE VIEW robody_gp_put_ssmi AS

  SELECT entryno,            //     
         varno,              //     MDBVNM   body
         press@body,         //     MDBPPP   body
         obsvalue,           //     MDBVAR   body
         obs_error,          //     MDBOER   errstat
         final_obs_error,    //     MDBFOE   errstat
         press@ssmi_body,    //     MDB1DVPS ssmi_body
         q_1@ssmi_body,          //     MDB1DVBQ ssmi_body
         q_2@ssmi_body,          //     MDB1DVAQ ssmi_body
         temp_1@ssmi_body,       //     MDB1DVBT ssmi_body
         temp_2@ssmi_body,       //     MDB1DVAT ssmi_body
         rain_1@ssmi_body,         //     MDB_RAIN_AT_SSMI_BODY
         snow_1@ssmi_body,         //     MDB_SNOW_AT_SSMI_BODY
         clw_1@ssmi_body,          //     MDB_CLW_AT_SSMI_BODY
         ciw_1@ssmi_body,          //     MDB_CIW_AT_SSMI_BODY
         cc_1@ssmi_body,           //     MDB_CC_AT_SSMI_BODY
         rain_2@ssmi_body,         //     MDB_RAIN_AT_SSMI_BODY
         snow_2@ssmi_body,         //     MDB_SNOW_AT_SSMI_BODY
         clw_2@ssmi_body,          //     MDB_CLW_AT_SSMI_BODY
         ciw_2@ssmi_body,          //     MDB_CIW_AT_SSMI_BODY
         cc_2@ssmi_body,           //     MDB_CC_AT_SSMI_BODY
         rad_obs@ssmi_body,      //     MDB_RAD_OBS_AT_SSMI_BODY
         rad_fg_depar@ssmi_body, //     MDB_RAD_FG_DEPAR_AT_SSMI_BODY
         rad_an_depar@ssmi_body, //     MDB_RAD_AN_DEPAR_AT_SSMI_BODY
         rad_obs_err@ssmi_body,  //     MDB_RAD_OBS_ERR_AT_SSMI_BODY
         rad_bias@ssmi_body,     //     MDB_RAD_BIAS_AT_SSMI_BODY
         rad_fg_3d@ssmi_body,    //     MDB_RAD_FG_3D_AT_SSMI_BODY
         rad_4dan@ssmi_body,     //     MDB_RAD_4DAN_AT_SSMI_BODY
         tcwv_fg@body,           //     MDB1BPWS
         tcwv_fg_err@ssmi_body,      //     MDB1DREP

  FROM   timeslot_index, index, hdr, body, errstat, sat, ssmi, ssmi_body
  WHERE  timeslot == $tslot AND obstype == 7 AND codetype == 215 AND (sensor == 6 OR sensor == 9 OR sensor == 10 OR sensor == 17)
;
