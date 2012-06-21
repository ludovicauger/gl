READONLY;

SET $tslot = -1;

CREATE VIEW manda_gene_body AS
SELECT varno, status@body
FROM  index, hdr, body
WHERE tslot = $tslot
