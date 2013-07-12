//
//-- ODB/SQL file 'robody_mwave_put_ssmi.sql'
//

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robody_mwave_put_ssmi AS

  SELECT seqno,               // r/o MUST BE FIRST hdr
         entryno,            //     
         varno,              //     MDBVNM   body
         vertco_reference_1@body,         //     MDBPPP   body
         obsvalue,           //     MDBVAR   body
         tbvalue@allsky_body,            //     MDB_TBVALUE   allsky body
         tbvaluetl@allsky_body,          //     MDB_TBVALUETL allsky body
         tbvaluead@allsky_body,          //     MDB_TBVALUEAD allsky body
         datum_status@body,        //     MDBDSTA body
         biascorr,           //     MDBTORB  body
         tbclear,            //     MDB_TBCLEAR
         obs_error,          //     Only needed to pass an out-of-date qc check 
         final_obs_error,    //     MDBFOE   errstat
         datum_tbflag@allsky_body,             //    MDB_DATUM_TBFLAG allsky_body 
    	 emis_fg,           // MDB_EMIS_RETR 
  FROM   timeslot_index, index, hdr, body, errstat, allsky_body, radiance_body
  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 AND varno == 119 
  ORDERBY seqno
;
