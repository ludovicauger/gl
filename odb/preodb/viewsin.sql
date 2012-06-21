CREATE VIEW in_desc AS
  SELECT andate, antime
    FROM desc
;

SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

SET $varno1 = -1;
SET $varno2 = -1;

SET $press_min =  0;
SET $press_max = -1;

SET $channel_no = -1;

//== SYNOP, DRIBU & PAOB ==

CREATE VIEW in_surf_hdr AS
  SELECT lat, lon
    FROM hdr
   WHERE obstype = $obstype
     AND status.active@hdr AND NOT status.rejected@hdr
;

CREATE VIEW in_surf_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, update, errstat
   WHERE obstype = $obstype
     AND (varno = $varno1 OR varno = $varno2)
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;

//== AIREP, TEMP/PILOT & SATOB ==

CREATE VIEW in_plev_hdr AS
  SELECT lat, lon
    FROM hdr
   WHERE (obstype = $obstype OR ($obstype = 5 AND obstype = 6))
     AND status.active@hdr AND NOT status.rejected@hdr
;

CREATE VIEW in_plev_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, update, errstat
   WHERE (obstype = $obstype OR ($obstype = 5 AND obstype = 6))
     AND (varno = $varno1 OR varno = $varno2)
     AND ($press_max >= abs(press)/100 > $press_min)
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;

//== SATELLITES with BRIGHTNESS TEMPERATURE only ==

CREATE VIEW in_sat_hdr AS
  SELECT lat, lon
    FROM hdr
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND sensor = $sensor
     AND status.active@hdr AND NOT status.rejected@hdr
;

CREATE VIEW in_sat_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, update, errstat
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND sensor = $sensor
     AND press = $channel_no
     AND varno = $rawbt
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;


//== SSM/I ==

CREATE VIEW in_ssmi_hdr AS
  SELECT lat, lon
    FROM hdr
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
//     AND status.active@hdr AND NOT status.rejected@hdr
;

CREATE VIEW in_ssmi_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, update, errstat
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND press = $channel_no
     AND varno = $rawbt
//     AND status.active@hdr  AND NOT status.rejected@hdr
//     AND status.active@body AND NOT status.rejected@body
;

CREATE VIEW in_ssmiretr_hdr AS
  SELECT lat, lon
    FROM hdr
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND status.active@hdr AND NOT status.rejected@hdr
;

CREATE VIEW in_ssmiretr_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, update, errstat
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND varno = $varno1
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;

//== SCATT ==

CREATE VIEW in_scatt_hdr AS
  SELECT lat, lon
    FROM hdr
   WHERE obstype = $obstype
     AND status.active@hdr AND NOT status.rejected@hdr
;

CREATE VIEW in_scatt_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, update, errstat
   WHERE obstype = $obstype
     AND (varno = $varno1 OR varno = $varno2)
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body // AND NOT status.rejected@body
;

//== OZONE (SBUV & TOMS) ==

CREATE VIEW in_sbuv_hdr AS
  SELECT lat, lon
    FROM hdr, sat, 
#ifdef ECMA
reo3
#endif
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND status.active@hdr AND NOT status.rejected@hdr
#ifdef ECMA
     AND number_layers@reo3 = 6
     AND (instrument_type@reo3 = 624 OR instrument_type@reo3 = 625)
#endif
;

CREATE VIEW in_sbuv_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, sat, 
#ifdef ECMA
reo3, 
#endif
body, update, errstat
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
#ifdef ECMA
     AND number_layers@reo3 = 6
     AND (instrument_type@reo3 = 624 OR instrument_type@reo3 = 625)
#endif
     AND varno = $o3lay
     AND ($press_max > abs(press) >= $press_min)
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;

CREATE VIEW in_toms_hdr AS
  SELECT lat, lon
    FROM hdr, sat, 
#ifdef ECMA
reo3
#endif
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND status.active@hdr AND NOT status.rejected@hdr
#ifdef ECMA
     AND number_layers@reo3 = 1
     AND (instrument_type@reo3 = 431 OR instrument_type@reo3 = 170)
#endif
;

CREATE VIEW in_toms_body AS
  SELECT lat, lon, seqno, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, sat, 
#ifdef ECMA
reo3, 
#endif
body, update, errstat
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
#ifdef ECMA
     AND number_layers@reo3 = 1
     AND (instrument_type@reo3 = 431 OR instrument_type@reo3 = 170)
#endif
     AND varno = $o3lay
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;
