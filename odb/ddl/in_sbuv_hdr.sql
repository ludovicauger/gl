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
