READONLY;
CREATE VIEW ecma_hdr_4_psbias AS
SELECT seqno, body.len,
//        1       2
//     rdbflag@hdr, obstype, instrument_type, code_type, status@hdr, event1@hdr,
//        3         4        5                  6         7           8
       rdbflag@hdr, obstype, insttype, codetype, status@hdr, event1@hdr,
//        3         4        5           6        7           8
       lat, lon, statid, time, date, source,
//      9   10    11      12    13    14
       stalt, modoro, anemoht, baroht, numlev, subtype, bufrtype, station_type
//      15      16       17     18       19      20       21           22
FROM hdr
WHERE obstype=1 OR obstype=4
ORDERBY date, time
;
