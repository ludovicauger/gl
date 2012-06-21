READONLY;
CREATE VIEW ecma_body_4_rstrhbias AS
SELECT seqno, body.len,
//        1        2
       varno,
//       3 
       anflag, status@body,
//       4        5
       press, obsvalue, fg_depar, an_depar,
//       6       7         8         9 
       biascorr, event1@body, event2@body
//      10           11            12
//     repres_error
FROM  hdr, body
//FROM  hdr, body
WHERE obstype=5
//ORDERBY date, time
;
