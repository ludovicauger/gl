CREATE VIEW cycle_biasprep_robhdr AS
SELECT  
   body.len,codetype, ident, sensor,         //  table hdr
   date, time, lat, lon                      //  table hdr
FROM  hdr
WHERE  (obstype = $satem)
 AND   (codetype = $atovs)
