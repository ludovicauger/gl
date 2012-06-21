READONLY;

SET $use_twindow = 0;
SET $refdate=0; // Reference date (OBSTAT_BASEDATE's yyyymmdd)
SET $reftime=0; // Reference time (OBSTAT_BASEDATE's hhmmss)
SET $refdt_l=0; // Left delta margin  (usually : - OBSTAT_TSTEP/2 + 1 minute)
SET $refdt_r=0; // Right delta margin (usually : + OBSTAT_TSTEP/2 ... exact)

CREATE VIEW obstat_tovs AS 
SELECT
//obschar, varno, sensor, 
  codetype, varno, sensor,
//   1         2      3
  lat, lon, press, time, obsvalue, fg_depar, an_depar, 
// 4    5     6     7       8         9        10 
  obs_error, fg_error,
//   11         12
  lores@update_1, hires@update_1, lores@update_2,
//   13                14             15
  fg_check_1, fg_check_2,
//   16           17
  biascorr, date, statid,
//   18      19     20
  status@body, status@hdr, event1@hdr, rdbflag@hdr,
//   21           22          23           24
  rdbflag@body, event1@body, anflag,
//   25           26          27
  insttype, retrtype, areatype,          scanline
//   28                 29          30       31
FROM index, hdr, body, update_1,update_2, errstat, sat, atovs
WHERE ( $use_twindow = 0) OR
      ( $use_twindow > 0 AND
        twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r))
;
