//
// For obstat (from /home/rd/mpi/obstat_odb_src/obstat.sql on 9-Nov-2002)
//

READONLY;
CREATE VIEW obstat AS SELECT
  obschar, varno, sensor, lat, lon, press, time, obsvalue,
  fg_depar, an_depar, obs_error, fg_error,
  lores@update_1, hires@update_1, lores@update_2,
  fg_check_1, fg_check_2,
  status@body, status@hdr, event1@hdr, rdbflag@hdr,
  rdbflag@body, event1@body, anflag,
  biascorr, date, statid
FROM hdr, body, update_1,update_2, errstat
;

