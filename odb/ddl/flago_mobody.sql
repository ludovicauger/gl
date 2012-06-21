CREATE VIEW flago_mobody AS
SELECT
   seqno,
   entryno,
   anflag,status@body, event1@body, blacklist@body   
FROM index, hdr, body
