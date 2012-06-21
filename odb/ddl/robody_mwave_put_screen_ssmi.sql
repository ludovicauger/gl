//
//-- ODB/SQL file 'robody_mwave_put_screen_ssmi.sql'
//

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robody_mwave_put_screen_ssmi AS

  SELECT seqno,               // r/o MUST BE FIRST hdr
         entryno,            //     
         varno,              //     MDBVNM   body
         press@body,         //     MDBPPP   body
         obsvalue,           //     MDBVAR   body
         tbvalue,            //     MDBTBV   body
         tbvaluetl,          //     MDBTBVTL   body
         tbvaluead,          //     MDBTBVAD   body
         status@body,        //     MDBDSTA body
         biascorr,           //     MDBTORB  body
         obs_error,          //     MDBOER   errstat
         final_obs_error,    //     MDBFOE   errstat

  FROM   timeslot_index, index, hdr, body, errstat

  WHERE  (timeslot BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 AND varno == 119 AND (sensor == 6 OR sensor == 10 OR sensor == 9 OR sensor == 17)
;
