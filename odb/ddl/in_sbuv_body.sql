READONLY;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

SET $varno1 = -1;
SET $varno2 = -1;

SET $press_min =  0;
SET $press_max = -1;

SET $channel_no = -1;

//== SBUV ==

CREATE VIEW in_sbuv_body AS
  SELECT lat, lon, seqno, modoro,
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, 
#ifdef ECMA
sat, reo3, 
#endif
body, errstat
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
