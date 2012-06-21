CREATE VIEW manda_gene_hdr AS
SELECT body.len, tslot, obstype, obschar, status@hdr, ident
FROM  index, hdr 
