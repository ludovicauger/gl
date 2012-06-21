CREATE VIEW extrtovs_robody AS
SELECT entryno, 
   varno, press, obsvalue, biascorr, fg_depar     //  table body
FROM  index, hdr, body
WHERE  (obstype = $satem)
 AND   (obschar.codetype = $rtovs)
