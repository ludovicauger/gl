READONLY;
CREATE VIEW ecma_body_4_psbias AS
SELECT seqno, body.len,
//        1        2
       varno, entryno, vertco_type,
//       3        4         5
       anflag, status@body, rdbflag@body,
//       6        7               8
       event1@body, event2@body, ppcode@body,
//       9             10            11
       press, obsvalue, fg_depar, fg_error,
//      12      13        14         15
       press_rl, an_depar, final_obs_error, obs_error, pers_error,
//      16         17        18               19        20
       repres_error, biascorr, date, time
//      21            22        23    24
FROM  hdr, body, errstat
WHERE obstype=1 OR obstype=4
ORDERBY date, time
;
