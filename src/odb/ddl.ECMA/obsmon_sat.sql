SET $obstype=-1;
SET $varno=-1;
SET $sensor=-1;
SET $press=-1;
SET $statid=-1;

CREATE VIEW obsmon_sat
SELECT
obstype@hdr,codetype@hdr,satellite_identifier,varno,lat@hdr,lon@hdr,vertco_type@body,vertco_reference_1@body,sensor@hdr,date,time@hdr,report_status.active@hdr,report_status.blacklisted@hdr,report_status.passive@hdr,report_status.rejected@hdr,datum_status.active@body,datum_status.blacklisted@body,datum_status.passive@body,datum_status.rejected@body,datum_anflag.final,an_depar,fg_depar,obsvalue,final_obs_error@errstat,biascorr_fg,lsm@modsurf
FROM hdr,body,modsurf,errstat,sat WHERE 
( obstype@hdr = $obstype ) AND 
( varno@body = $varno ) AND 
( sensor@hdr = $sensor ) AND
( vertco_reference_1@body = $press ) AND 
( satellite_identifier = $statid ) AND
( an_depar IS NOT NULL )
