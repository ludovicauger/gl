READONLY;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

SET $varno1 = -1;
SET $varno2 = -1;

SET $press_min =  0;
SET $press_max = -1;

SET $channel_no = -1;

//== AIREP, TEMP/PILOT & SATOB ==

CREATE VIEW in_plev_body AS
  SELECT lat, lon, seqno, modoro, 
         varno, obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error
    FROM hdr, body, errstat
   WHERE (obstype = $obstype OR ($obstype = 5 AND obstype = 6))
     AND (varno = $varno1 OR varno = $varno2)
     AND ($press_max >= abs(press)/100 > $press_min)
     AND status.active@hdr  AND NOT status.rejected@hdr
     AND status.active@body AND NOT status.rejected@body
;
