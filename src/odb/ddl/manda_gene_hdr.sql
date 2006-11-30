READONLY;

SET $tslot = -1;

CREATE VIEW manda_gene_hdr AS
SELECT body.len, procid, obstype, codetype, status@hdr, ident, sensor
FROM  index, hdr 
WHERE tslot = $tslot
