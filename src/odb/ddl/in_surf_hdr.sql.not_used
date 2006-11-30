READONLY;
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
