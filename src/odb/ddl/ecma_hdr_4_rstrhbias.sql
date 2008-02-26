READONLY;
CREATE VIEW ecma_hdr_4_rstrhbias AS
SELECT seqno, body.len,
//        1       2
       obstype, codetype, bufrtype, subtype, status@hdr,
//        3         4        5        6         7
       lat, lon, statid, date, time,
//      8    9    10      11    12
       stalt, sonde_type, rdbflag@hdr, event1@hdr, event2@hdr,
//      13      14            15          16           17
FROM hdr
WHERE obstype=5
//ORDERBY date, time
;
