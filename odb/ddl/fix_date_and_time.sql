CREATE VIEW fix_date_and_time AS
  SELECT date, time
    FROM hdr
   WHERE mod(time,100) = 60
;
