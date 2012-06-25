READONLY;

SET $use_twindow = 0;
SET $refdate=0; // Reference date (OBSTAT_BASEDATE's yyyymmdd)
SET $reftime=0; // Reference time (OBSTAT_BASEDATE's hhmmss)
SET $refdt_l=0; // Left delta margin  (usually : - OBSTAT_TSTEP/2 + 1 minute)
SET $refdt_r=0; // Right delta margin (usually : + OBSTAT_TSTEP/2 ... exact)

SET $body_min =  1;
SET $body_max = -1;

CREATE VIEW obstat_reo3 AS 
SELECT
// --------- Real part of sql request -------------
   varno, lat, lon, press,
//   1     2    3     4
  obsvalue, fg_depar, an_depar, obs_error, fg_error,
//   5        6          7          8         9   
  final@update_1, hires@update[min(2,$nmxupd)], final@update[min(2,$nmxupd)],
//   10              11               12
  fg_check_1, fg_check_2, biascorr, statid, biasctrl,
//   13          14         15        16      17
  solar_elevation@reo3, press_rl, quality_retrieval@reo3,
//   18                     19           20
// --------- Integer part of sql request -------------
  codetype, sensor, time, date, 
//   21      22      23    24  
  status@body, status@hdr, event1@hdr, rdbflag@hdr,
//    25          26          27          28
  anflag, event1@body,
//   29        30    
// --------- Auxiliary part of sql request (only used in odbread.F90)
  product_type@reo3
//  31

FROM hdr, body, update[1:min(2,$nmxupd)], errstat, sat, reo3
WHERE (($body_max == -1) OR
       (#body BETWEEN $body_min AND $body_max))   // delta-rows is $OBSTAT_BODY_CHUNK
      AND
      (( $use_twindow = 0) OR
       ( $use_twindow > 0 AND
         twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r)))
;

