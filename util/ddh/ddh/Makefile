#
#-----------------------------------------------
# Makefile area.
#-----------------------------------------------
#

all: ddhi ddhr ddht ddhbg ddhif ddhmech ddh-asc2lfa mot ddh-lfi2lfa

ddh-asc2lfa: ddh-asc2lfa.F90
	$(FC) -o $@ ddh-asc2lfa.F90 $(LIBLFA8)

ddhmech: ddhmech.F90
	$(FC) -o $@ ddhmech.F90 $(LIBLFA8)

ddhif: ddhif.F90
	$(FC) -o $@ ddhif.F90 $(LIBLFA8)

ddhbg: ddhbg.F90 pridocf.F90
	$(FC) -o $@ ddhbg.F90 pridocf.F90 $(LIBLFA8)

ddhi: ddhi.F90 modulo.F90 dates.F90 lisc.F90 ddhi_subr.F90
	$(FC) -o $@ ddhi.F90 modulo.F90 dates.F90 lisc.F90 ddhi_subr.F90 $(LIBLFA8)

ddhr: ddhr.F90 pridocf.F90 modulo.F90 dates.F90 fillzero.F90
	$(FC) -o $@ ddhr.F90 pridocf.F90 modulo.F90 dates.F90 fillzero.F90 $(LIBLFA8)

ddht: ddht.F90 dates.F90 modulo.F90 ddhpar.h ddht_yom_ent.h
	$(FC) -o $@ ddht.F90 dates.F90 modulo.F90 $(LIBLFA8)

mot: mot.F90 caracteres.F90 getargp.F90
	$(FC) -o $@ mot.F90 caracteres.F90 getargp.F90

ddh-lfi2lfa: ddh-lfi2lfa.F90 ddhpar.h liste_art_lfi.F90
	$(FC) -o $@ ddh-lfi2lfa.F90 liste_art_lfi.F90 $(LIBLFA8) $(LIBLFI)

clean: 
	rm -f *.o *.a ddhi ddhr ddht ddhbg ddhif ddhmech ddh-asc2lfa mot ddh-lfi2lfa *.lf95.exe
