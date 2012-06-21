CREATE VIEW cycle_biasprep_robody AS
SELECT entryno,
   varno, press, obsvalue, biascorr, fg_depar, an_depar  //  table body
FROM  index, hdr, body
WHERE  (obstype = $satem)
 AND   (obschar.codetype = $atovs)
