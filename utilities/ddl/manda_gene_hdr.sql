READONLY;

SET $tslot = -1;

CREATE VIEW manda_gene_hdr AS
SELECT body.len, obstype, obschar, status@hdr, ident
FROM  index, hdr 
WHERE tslot = $tslot
