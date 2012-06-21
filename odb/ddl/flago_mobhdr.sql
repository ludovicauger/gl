CREATE VIEW flago_mobhdr AS
SELECT
   seqno,
   abnob,
   body.len,
   event1, blacklist
FROM index, hdr
