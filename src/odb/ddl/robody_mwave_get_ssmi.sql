//
//-- ODB/SQL file 'robody_mwave_get_ssmi.sql'
//

READONLY;

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robody_mwave_get_ssmi AS

  SELECT seqno,         // MDBONM (used to build MLNKH2B)
         vertco_reference_1@body,         // MDBPPP
         datum_status@body,               // MDBDSTA body
         obsvalue,      // MDBVAR
         tbvaluead@allsky_body,           // MDB_TBVALUEAD   body
         final_obs_error, // MDBFOE   errstat
         datum_tbflag@allsky_body,        // MDB_DATUM_TBFLAG allsky_body
	     emis_fg,                       // MDB_EMIS_FG 
         varbc_ix,      // MDB_VARBC_IX_AT_BODY
  FROM   timeslot_index, index, hdr, body, errstat, allsky_body, radiance_body
  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 AND varno == 119 
  ORDERBY seqno

;
