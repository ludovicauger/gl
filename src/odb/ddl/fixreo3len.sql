//
//-- ODB/SQL file 'fixreo3len.sql'
//
//   New:  07-Mar-2006
//

CREATE VIEW fixreo3len
SELECT body.len, reo3_body UPDATED // this fetches 3 columns: 1) body.len 
                           //                         2) reo3_body.offset@reo3
                           //                         3) reo3_body.len@reo3
FROM hdr, sat, reo3
;
