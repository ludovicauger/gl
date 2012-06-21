READONLY;

SET $use_twindow = 0;
SET $refdate=0; // Reference date (OBSTAT_BASEDATE's yyyymmdd)
SET $reftime=0; // Reference time (OBSTAT_BASEDATE's hhmmss)
SET $refdt_l=0; // Left delta margin  (usually : - OBSTAT_TSTEP/2 + 1 minute)
SET $refdt_r=0; // Right delta margin (usually : + OBSTAT_TSTEP/2 ... exact)

CREATE VIEW obstat AS 
SELECT
  obschar, varno, sensor, 
  lat, lon, press, time, obsvalue, fg_depar, an_depar, 
  obs_error, fg_error,
  lores@update_1, hires@update_1, lores@update_2,
  fg_check_1, fg_check_2,
  biascorr, date, statid,
  status@body, status@hdr, event1@hdr, rdbflag@hdr,
  rdbflag@body, event1@body, anflag
FROM hdr, body, update_1,update_2, errstat
WHERE ( $use_twindow = 0) OR
      ( $use_twindow > 0 AND
        twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r))
;
