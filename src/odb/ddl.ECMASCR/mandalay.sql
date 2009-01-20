CREATE VIEW mandalay
SELECT 
obstype@hdr, codetype@hdr, statid, varno,lat@hdr,lon@hdr,vertco_type@body,press@body,sensor@hdr, date,time@hdr,status.active@hdr, status.blacklisted@hdr, status.passive@hdr, status.rejected@hdr,status.active@body, status.blacklisted@body, status.passive@body, status.rejected@body,  an_depar, fg_depar, obsvalue, final_obs_error@errstat 
FROM  hdr,desc,body,errstat
WHERE (varno /= 91 ) AND (an_depar is not NULL)
