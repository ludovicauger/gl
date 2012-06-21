      SUBROUTINE FACILE ( KREP, KNUMER, CDPREF, KNIVAU, CDSUFF, KCHAMP,
     S                    LDCOSP )
#include "facom0.h"
C****
C      Sous-programme de LECTURE d'un CHAMP HORIZONTAL sur un fichier
C     ARPEGE.
C       ( Champ d'Interet en LEcture )
C**
C    Arguments : KREP   (Sortie) ==> Code-reponse du sous-programme;
C                KNUMER (Entree) ==> Numero de l'unite logique;
C                CDPREF (Entree) ==> Prefixe eventuel du nom d'article;
C                KNIVAU (Entree) ==> Niveau vertical eventuel;
C                CDSUFF (Entree) ==> Suffixe eventuel du nom d'article;
C    ( Tableau ) KCHAMP (Sortie) ==> Valeurs REELLES du champ lu;
C                LDCOSP (Entree) ==> Vrai si le champ est represente
C                                    par des coefficients spectraux.
C     MODIF:
C     JM AUDOIN GMAP/EXT 10/05/95 intro de IVALC3 pour eviter ecrasement
#include "facomp.h"
#include "facom1.h"
#include "precision.h"
C
      INTEGER KREP, KNUMER, KNIVAU
C
      INTEGER IREP, ILPRFU, ILSUFU, ILNOMU, ILONGA, IRANG, INIMES
      INTEGER ILPREF, ILSUFF, IPOFIN
      INTEGER ILCHAM, ISTRIA, IVALC1, IVALC2, J, IDECAL, ICPACK, IPUILA
      INTEGER ITRONC, IIND, ILOW, IHIGH, JTRON, IDIMNC, ILDISP, INBITS
      INTEGER IL, IADD, IRANGC, IARR, IILCHAM, INDECO, IERR, IPOSEX
      INTEGER IVALC3, IVALC4, IVALC5, IJLENV, IJLENF, IDIZAI, IUNITE
C
      INTEGER (KIND=JPDBLE) KCHAMP (*),IVALCO(JPXCHA+2),ICHAUX(JPXCHA)
      INTEGER IB1PAR (JPLB1P), IB2PAR (JPLB2P)
C
      REAL ZFOHYB (2)
C
      LOGICAL LLVERF, LLRLFI, LDCOSP, LLARPE, LLCOSP, LLNOMU,LLMLAM
C
      CHARACTER CDPREF*(*), CDSUFF*(*)
      CHARACTER CLPREF*(JPXNOM), CLSUFF*(JPXSUF)
C
#include "facom2.h"
C**
C     1.  -  CONTROLES ET INITIALISATIONS.
C-----------------------------------------------------------------------
C
      LLVERF=.FALSE.
      LLRLFI=.FALSE.
      LLNOMU=.FALSE.
      ILPRFU=LEN (CDPREF)
      ILSUFU=LEN (CDSUFF)
      CALL FANUMU (KNUMER,IRANG)
C
      IF (IRANG.EQ.0) THEN
        IREP=-51
        GOTO 1001
      ENDIF
C
C         Verrouillage eventuel du fichier.
C
      IF (LFAMUL) CALL LFIVER (VRFICH(IRANG),'ON')
      LLVERF=LFAMUL
C
      IF (LCREAF(IRANG)) THEN
        IREP=-85
        GOTO 1001
      ENDIF
C**
C     2.  -  FABRICATION DU NOM D'ARTICLE VIA LE SOUS-PROGRAMME "FANFAR"
C            ( controles de CDPREF, KNIVAU, CDSUFF inclus )
C-----------------------------------------------------------------------
C
      CALL FANFAR (IREP,IRANG,CDPREF,KNIVAU,CDSUFF,CLNOMA,IB1PAR(6),
     S             ILPRFU,ILSUFU,ILNOMU)
      IF (IREP.NE.0) GOTO 1001
      LLNOMU=.TRUE.
C**
C     3.  -  LECTURE DE L'ARTICLE SUR LE FICHIER, CONTROLES, DECODAGE.
C-----------------------------------------------------------------------
C
      CALL LFINFO (IREP,KNUMER,CLNOMA(1:ILNOMU),ILONGA,IPOSEX)
C
      IF (IREP.NE.0) THEN
        LLRLFI=.TRUE.
        GOTO 1001
      ELSEIF (ILONGA.EQ.0) THEN
        IREP=-89
        GOTO 1001
      ELSEIF (ILONGA.GT.JPXCHA) THEN
        IREP=-90
        GOTO 1001
      ENDIF
C
      CALL LFILEC (IREP,KNUMER,CLNOMA(1:ILNOMU),IVALCO,ILONGA)
      LLRLFI=IREP.NE.0
      IF (LLRLFI) GOTO 1001
C
      IF (IVALCO(1).LT.0.OR.IVALCO(1).GT.2.OR.
     S    IVALCO(2).LT.0.OR.IVALCO(2).GT.1.OR.
     S    (IVALCO(1).GT.0.AND.IVALCO(2).EQ.1.AND.IVALCO(4).LT.0)) THEN
        IREP=-91
        GOTO 1001
      ELSE
        LLARPE=IVALCO(1).EQ.2
        LLCOSP=IVALCO(2).EQ.1
      ENDIF
C
      IF ((LLCOSP.AND..NOT.LDCOSP).OR.(.NOT.LLCOSP.AND.LDCOSP)) THEN
        IREP=-92
        GOTO 1001
      ENDIF
C
      IRANGC=NUCADR(IRANG)
      LLMLAM=LIMLAM(IRANGC)
C
      IF (LDCOSP) THEN
        IF (LLMLAM) THEN
           ILCHAM=NSFLAM(IRANGC)
        ELSE    
           ILCHAM=(1+MTRONC(IRANGC))**2
        ENDIF   
      ELSE
        ILCHAM=NVAPDG(IRANGC)
      ENDIF
C
      IF (IVALCO(1).EQ.0) THEN
C
C          Cas ou il n'y a aucun codage... controle longueur d'article
C
        IF (ILONGA.LT.(ILCHAM+2)) THEN
          IREP=-93
          GOTO 1001
        ELSEIF (ILONGA.GT.(ILCHAM+2)) THEN
          IREP=-94
          IF (LLMOER(IREP,IRANG)) GOTO 1001
        ENDIF
C
C           Transfert du tableau d'entree a la suite des 2 valeurs
C     documentaires stockees en debut d'article.
C
        DO 301 J=1,ILCHAM
        KCHAMP(J)=IVALCO(2+J)
  301   CONTINUE
C
      ELSE
C*
C     3.1 -  DECODAGE GRIB PROPREMENT DIT (STANDARD OU NON).
C-----------------------------------------------------------------------
C
        IDECAL=1+2*IVALCO(1)
        IF (LDCOSP) IDECAL=IDECAL+2
        IVALC3=IVALCO(3)
        IVALC4=IVALCO(4)
        IVALC5=IVALCO(5)
        IF (LDCOSP.AND.LLMLAM) THEN
          ITRONC=MTRONC(IRANGC)
          ISTRIA=NOZPAR(4,IRANGC)-NOZPAR(3,IRANGC)+1
          DO 310 JTRON=1,ITRONC 
            IADD=4*(IVALC4+1-JTRON)
            IF (IADD.LE.0) IADD=4
            ISTRIA=ISTRIA+IADD
 310      CONTINUE
          IILCHAM=ILCHAM-ISTRIA
          CALL DECOGA(ICHAUX,IILCHAM,INBITS,NBIMAC,IB1PAR,IB2PAR,
     S               ZFOHYB(1),2,IVALCO(IDECAL+1),JPXCHA-IDECAL,
     S               INDECO,IJLENV,IJLENF,ICPACK,IPUILA,IERR,
     S               IVALCO(IDECAL-1),IVALCO(IDECAL),LLARPE)
          IIND=0
          DO 320 JTRON=1,ITRONC      
          ILOW=2+2*JTRON+1
	  IADD=4*(IVALC4+1-JTRON)
          IF (IADD.LE.0) IADD=4  
          DO 320 J=NOZPAR(ILOW,IRANGC)+IADD,NOZPAR(ILOW+1,IRANGC)
	  IIND=IIND+1        
          KCHAMP(J)=ICHAUX(IIND)
 320      CONTINUE          
        ELSE                         
          CALL DECOGA (KCHAMP,ILCHAM,INBITS,NBIMAC,IB1PAR,IB2PAR,
     S               ZFOHYB(1),2,IVALCO(IDECAL+1),JPXCHA-IDECAL,
     S               INDECO,IJLENV,IJLENF,ICPACK,IPUILA,IERR,
     S               IVALCO(IDECAL-1),IVALCO(IDECAL),LLARPE)
        ENDIF
C
        IF (IERR.EQ.-2) THEN
          IREP=-93
          GOTO 1001
        ELSEIF (IERR.NE.0) THEN
          IREP=-200+IERR
          GOTO 1001
        ELSEIF (IVALC3.NE.INBITS.OR.(LDCOSP.AND.
     S          ((ICPACK.NE.IVALC4.AND..NOT.LLMLAM)
     S   .OR.(.NOT.LLMLAM.AND.IPUILA.NE.IVALC5)))) THEN                  
          IREP=-95
          GOTO 1001
        ELSEIF (IB1PAR(4).GT.64) THEN
C
C     Controle effectue s'il y a un bloc 2 en retour du decodage.
C
          IDIZAI=IB2PAR(1)/10
          IUNITE=IB2PAR(1)-IDIZAI*10
C
          IF ((LDCOSP.AND..NOT.LLMLAM.AND.
     S     (IUNITE.NE.0.OR.IDIZAI.LT.5.OR.IDIZAI.GT.8))
     S    .OR.(.NOT.LDCOSP.AND.
     S         (IUNITE.NE.4.OR.IDIZAI.LT.0.OR.IDIZAI.GT.3))) THEN
            IREP=-95
            GOTO 1001
          ENDIF
C
        ENDIF
        IF (LDCOSP.AND.LLMLAM) THEN
          ICPACK=IVALC4
          IPUILA=IVALC5
        ENDIF          
C
        IF (LDCOSP) THEN
C
          IF (LLARPE) THEN
            IF (LLMLAM) THEN
              IPOFIN=IDECAL+INDECO+ISTRIA
            ELSE   
              IDIMNC=(1+ICPACK)**2
              IPOFIN=IDECAL+INDECO+IDIMNC
            ENDIF            
C
            IF (ILONGA.LT.IPOFIN) THEN
              IREP=-93
              GOTO 1001
            ELSEIF (ILONGA.GT.IPOFIN) THEN
              IREP=-94
              IF (LLMOER(IREP,IRANG)) GOTO 1001
            ENDIF
C*
C     3.2 -  TRANSFERT DES COEFFICIENTS SPECTRAUX NON COMPACTES.
C-----------------------------------------------------------------------
C        (et non fournis par DECOGA) stockes en fin d'article.
C
            IF (LLMLAM) THEN
	       IIND=0
	       DO 3201 JTRON=0,ITRONC
	       IL=2+2*JTRON+1
	       ILOW=NOZPAR(IL,IRANGC)
	       IF (JTRON.EQ.0) THEN
	          IHIGH=NOZPAR(IL+1,IRANGC)
	       ELSE
	          IHIGH=ILOW+4*(ICPACK+1-JTRON)-1
	          IF (IHIGH.LE.ILOW) IHIGH=ILOW+3
	       ENDIF     
	       DO 3201 J=ILOW,IHIGH
	       IIND=IIND+1
               KCHAMP(J)=IVALCO(IDECAL+INDECO+IIND)
 3201          CONTINUE         
            ELSE
              DO 321 J=1,IDIMNC
              KCHAMP(J)=IVALCO(IDECAL+INDECO+J)
  321         CONTINUE
            ENDIF
C
          ENDIF
C*
C     3.3 -  SI NECESSAIRE, RECONSTITUTION DU SPECTRE.
C-----------------------------------------------------------------------
C
          IF (IPUILA.NE.0) THEN
            CALL FARCIS (IREP,IRANG,KCHAMP,ICPACK,IPUILA)
            IF (IREP.NE.0) GOTO 1001
          ENDIF
C
        ENDIF
C
      ENDIF
C**
C    10.  -  PHASE TERMINALE : MESSAGERIE, AVEC "ABORT" EVENTUEL,
C            VIA LE SOUS-PROGRAMME "FAIPAR" .
C-----------------------------------------------------------------------
C
 1001 CONTINUE
      KREP=IREP
      LLFATA=LLMOER (IREP,IRANG)
C
C        Deverrouillage eventuel du fichier.
C
      IF (LLVERF) CALL LFIVER (VRFICH(IRANG),'OFF')

      IF (LLFATA) THEN
        INIMES=2
      ELSE
        INIMES=IXNVMS(IRANG)
      ENDIF
C
      IF (.NOT.LLFATA.AND.INIMES.NE.2) RETURN
C
      CLNSPR='FACILE'
C
      IF (ILPRFU.GE.1) THEN
        ILPREF=MIN0 (ILPRFU,LEN (CLPREF))
        CLPREF(1:ILPREF)=CDPREF(1:ILPREF)
      ELSE
        ILPREF=8
        CLPREF(1:ILPREF)=CHAINC(:ILPREF)
      ENDIF
C
      IF (ILSUFU.GE.1) THEN
        ILSUFF=MIN0 (ILSUFU,LEN (CLSUFF))
        CLSUFF(1:ILSUFF)=CDSUFF(1:ILSUFF)
      ELSE
        ILSUFF=8
        CLSUFF(1:ILSUFF)=CHAINC(:ILSUFF)
      ENDIF
C
      IF (.NOT.LLNOMU) THEN
        ILNOMU=MIN0 (ILPREF,NCPCAD)
        CLNOMA(1:ILNOMU)=CLPREF(1:ILPREF)
      ENDIF
C
      WRITE (UNIT=CLMESS,FMT='(''KREP='',I4,'', KNUMER='',I3,
     S       '', CDPREF='''''',A,'''''', KNIVAU='',I6,
     S       '', CDSUFF='''''',A,'''''', LDCOSP= '',L1)')
     S   KREP,KNUMER,CLPREF(1:ILPREF),KNIVAU,CLSUFF(1:ILSUFF),LDCOSP
      CALL FAIPAR (KNUMER,INIMES,IREP,LLFATA,CLMESS,CLNSPR,
     S             CLNOMA(1:ILNOMU),LLRLFI)
C
      RETURN
      END





