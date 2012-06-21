CREATE VIEW amv2 AS
SELECT  date, time, lat, lon, satid, comp_method, qi_1, press,
        obsvalue, fg_depar, an_depar, u_old, v_old, seqno
FROM    hdr, body, sat, satob
WHERE   obstype=$satob 
  AND   varno IN ($u, $v)
ORDERBY seqno
;

