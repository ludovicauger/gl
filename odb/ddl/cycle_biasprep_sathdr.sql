CREATE VIEW cycle_biasprep_sathdr AS
SELECT 
   fov,                                           //  table atovs 
FROM  hdr, sat, atovs
WHERE  (obstype = $satem)
 AND   (obschar.codetype = $atovs)
