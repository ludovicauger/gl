UPDATED;
CREATE VIEW aeolus_auxmet_update_hdrflag AS
    SELECT date@hdr READONLY,
           time@hdr READONLY, 
           sonde_type@hdr READONLY,
           aeolus_hdrflag@aeolus_hdr 
     FROM hdr, aeolus_hdr
     WHERE sonde_type@hdr=1
;

