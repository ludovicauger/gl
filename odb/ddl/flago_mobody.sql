//
//-- ODB/SQL file 'flago_mobody.sql'
//
//   Last updated:  10-Oct-2001
//

UPDATED;

CREATE VIEW flago_mobody AS
SELECT
   seqno READONLY,
   entryno READONLY,
   anflag,status@body, event1@body, blacklist@body   
FROM hdr, body
