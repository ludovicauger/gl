READONLY;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

SET $varno1 = -1;
SET $varno2 = -1;

SET $press_min =  0;
SET $press_max = -1;

SET $channel_no = -1;

//== SATELLITES with BRIGHTNESS TEMPERATURE only ==

CREATE VIEW in_sat_body AS
  SELECT lat, lon, seqno, modoro, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, errstat
   WHERE obstype = $obstype 
     AND obschar.codetype = $codetype
     AND sensor = $sensor
     AND press = $channel_no
     AND varno = $rawbt
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;
