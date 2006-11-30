READONLY;
//== SYNOP obs. retrieved from PREODB ==

SET $varno1 = -1;
SET $varno2 = -1;

CREATE VIEW in_surface_body AS
  SELECT lat, lon, seqno,
         varno, obsvalue,
    FROM desc, hdr, body
   WHERE source <> ' ' AND obstype = 1
     AND (varno = $varno1 OR varno = $varno2)
;
