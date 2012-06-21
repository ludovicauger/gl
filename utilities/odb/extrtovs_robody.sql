CREATE VIEW extrtovs_robody AS
SELECT entryno, 
   varno, press, obsvalue, biascorr,              //  table body
   fg_depar                                       //  table update
FROM  index, hdr, body, update
WHERE  (obstype = $satem)
 AND   (obschar.codetype = $rtovs)
