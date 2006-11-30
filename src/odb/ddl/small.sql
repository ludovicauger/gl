CREATE VIEW small AS
SELECT
   lat, lon, trlat, trlon, zone, obstype 
FROM  index, hdr
