      SUBROUTINE FACINE ( KREP,   KRANG,  CDNOMA, KCHAMP, LDCOSP,
     S                    KVALCO, KLONGD, KB1PAR )
#include "facom0.h"
C****
C      Sous-programme INTERNE du logiciel de Fichiers ARPEGE:
C      PREPARATION (codage GRIB ou non) d'un CHAMP HORIZONTAL
C      destine a etre ecrit sur un fichier ARPEGE/ALADIN.
C       ( Codage Interne d'un (Nouveau ?) champ a Ecrire )
C**
C    Arguments : KREP   (Sortie) ==> Code-reponse du sous-programme;
C                KRANG  (Entree) ==> Rang de l'unite logique;
C                CDNOMA (Entree) ==> Nom d'article (prefabrique);
C    ( Tableau ) KCHAMP (Entree) ==> Valeurs REELLES du champ a ecrire;
C                LDCOSP (Entree) ==> Vrai si le champ est represente
C                                    par des coefficients spectraux;
C    ( Tableau ) KVALCO (Sortie) ==> Donnees destinees a l'ecriture;
C                KLONGD (Sortie) ==> Nombre de mots a ecrire;
C    ( Tableau ) KB1PAR (Entree+ ==> Image des parametres de la section
C                        Sortie)     1 de GRIB.
C*
C       En mode multi-taches, il doit y avoir verrouillage du fichier
C     concerne avant l'appel au sous-programme.
C
#include "precision.h"
C
#include "facomp.h"
#include "facom1.h"
C
      INTEGER KREP, KRANG, KLONGD
C
      INTEGER (KIND=JPDBLE) KCHAMP(*), KVALCO(*)
      INTEGER KB1PAR (JPLB1P)
C
      LOGICAL LDCOSP
C
      CHARACTER CDNOMA*(*)
C
      INTEGER ILCHAM, ISTRIA, IVALC1, IVALC2, J, IDECAL, ICPACK, IPUILA
      INTEGER ITRONC, IIND, ILOW, IHIGH, JTRON, IDIMNC, ILDISP, INBITS
      INTEGER IL, IADD, IRANGC, IARR, IILCHAM, INMOCC, IERR, INIMES
      INTEGER INUMER, IAUXIL
C
      INTEGER (KIND=JPDBLE) ICHAMP(JPXCHA), ICHAUX(JPXCHA)
      INTEGER IB2PAR (JPLB2P)
C
      LOGICAL LLARPE, LLMLAM
C
#include "facom2.h"
C**
C     1.  -  CONTROLES ET INITIALISATIONS.
C-----------------------------------------------------------------------
C
      IF (KRANG.LE.0.OR.KRANG.GT.JPNXFA) THEN
        KREP=-66
        GOTO 1001
      ENDIF
C
      ISTRIA=0
C**
C     2.  -  FABRICATION DE L'ARTICLE A ECRIRE SUR LE FICHIER.
C-----------------------------------------------------------------------
C
      IVALC1=NFGRIB(KRANG)
      LLARPE=IVALC1.EQ.2
      IRANGC=NUCADR(KRANG)
      LLMLAM=LIMLAM(IRANGC)
C
      IF (LDCOSP) THEN
C
        IF (LLMLAM) THEN
          IB2PAR(1)=34
          ILCHAM=NSFLAM(IRANGC)
        ELSE
          ILCHAM=(1+MTRONC(IRANGC))**2
          IB2PAR(1)=80
        ENDIF
C
	IVALC2=1
        INBITS=NBFCSP(KRANG) 
C
      ELSE
C
        ILCHAM=NVAPDG(IRANGC)
        IVALC2=0
        IB2PAR(1)=34
        INBITS=NBFPDG(KRANG)
C
      ENDIF
C
      IF (IVALC1.EQ.0) THEN
C
C          Cas ou il n'y a aucun codage...
C     transfert du tableau d'entree a la suite des 2 valeurs
C     documentaires stockees ci-dessus dans KVALCO.
C
        DO 301 J=1,ILCHAM
        KVALCO(2+J)=KCHAMP(J)
  301   CONTINUE
C
        KLONGD=2+ILCHAM
C
      ELSE
C
C          Cas avec codage GRIB (standard ou non).
C
        IDECAL=1+2*IVALC1
        KB1PAR(1)=98
        KB1PAR(2)=1
        KB1PAR(3)=254
        KB1PAR(4)=0
        KB1PAR(5)=255
        KB1PAR(9)=MOD (MADATE(1,KRANG),100)
C
        DO 302 J=2,JPLDAT
        KB1PAR(8+J)=MADATE(J,KRANG)
  302   CONTINUE
C
        IB2PAR(6)=2
        IPUILA=NPUFLA(KRANG)
        ITRONC=MTRONC(IRANGC)
        ICPACK=NSTROF(KRANG)
C
        IF (LDCOSP) THEN
C
C           Champ en coefficients spectraux... traitement particulier,
C     lie a la possibilite de compacter une (pseudo-)puissance de
C     laplacien du champ a la place du champ, de maniere a augmenter
C     la precision du champ en "aplanissant" le spectre.
C
          CALL FACSIM (KREP,KRANG,KCHAMP,ICHAMP,IPUILA,ICPACK)
          IF (KREP.NE.0) GOTO 1001
          IF (LLMLAM) THEN
C Copy the elements to be compacted from ICHAMP to a work array
C This is that part of the quarter-ellipse which is out of the triangle of no compacting.
C In addition, the axes of ellipse are also excluded because of zero-coefficients
            IIND=0
C
            DO 3021 JTRON=1,ITRONC
            ILOW=2+2*JTRON+1
            IADD=4* MAX(ICPACK+1-JTRON,1)
C
            DO 3021 J=NOZPAR(ILOW,IRANGC)+IADD,NOZPAR(ILOW+1,IRANGC)
            IIND=IIND+1
            ICHAUX(IIND)=ICHAMP(J)
 3021       CONTINUE
C Number of elements in sub-triangle+axes:ISTRIA
            ISTRIA=ILCHAM-IIND
            IDIMNC=0
          ELSE
            IDIMNC=(1+ICPACK)**2
            ISTRIA=IDIMNC
          ENDIF
C
          IDECAL=IDECAL+2
          ILDISP=JPXCHA-IDECAL-(IVALC1-1)*ISTRIA
C
          IF (.NOT.LLARPE) THEN
C
C            Recopie des coefficients spectraux "non compactes",
C     qui sont codes en fait sur 32 bits dans le cas standard de GRIB.
C
            DO 303 J=1,IDIMNC
            ICHAMP(J)=KCHAMP(J)
  303       CONTINUE
C
          ENDIF
C
        ELSE
C
C          Transfert du tableau d'entree dans un tableau local
C     de maniere a eviter l'ecrasement du tableau d'entree par "CODEGA".
C
          DO 305 J=1,ILCHAM
          ICHAMP(J)=KCHAMP(J)
  305     CONTINUE
C
          IDIMNC=0
          ILDISP=JPXCHA-IDECAL
        ENDIF
C*
C     3.1 -  CODAGE GRIB PROPREMENT DIT.
C-----------------------------------------------------------------------
C
        IARR=0
C
        IF (LDCOSP.AND.LLMLAM) THEN
          IILCHAM=ILCHAM-ISTRIA
          CALL CODEGA(ICHAUX,IILCHAM,INBITS,NBIMAC,KB1PAR,IB2PAR,
     S                SFOHYB(1,0,IRANGC),2,KVALCO(IDECAL+1),ILDISP,
     S                INMOCC,IARR,     0,IPUILA,IERR,
     S                KVALCO(IDECAL-1),KVALCO(IDECAL),LLARPE)
        ELSE
          CALL CODEGA(ICHAMP,ILCHAM,INBITS,NBIMAC,KB1PAR,IB2PAR,
     S                SFOHYB(1,0,IRANGC),2,KVALCO(IDECAL+1),ILDISP,
     S                INMOCC,IARR,ICPACK,IPUILA,IERR,
     S                KVALCO(IDECAL-1),KVALCO(IDECAL),LLARPE)
        ENDIF
C
        IF (IERR.NE.0) THEN
          KREP=-200+IERR
          GOTO 1001
        ELSEIF (LDCOSP) THEN
          KVALCO(4)=ICPACK
          KVALCO(5)=IPUILA
C
          IF (LLARPE) THEN
C*
C     3.2 -  TRANSFERT DES COEFFICIENTS SPECTRAUX NON COMPACTES.
C-----------------------------------------------------------------------
C        (et non traites par CODEGA) en fin d'article.
C
           IF (LLMLAM) THEN
C Copy nonpacked part of kchamp (sub-triangle+axes) into ichaux
             IIND=0
C
             DO 3201 JTRON=0,ITRONC
             IL=2+2*JTRON+1
             ILOW=NOZPAR(IL,IRANGC)
C
             IF (JTRON.EQ.0) THEN
               IHIGH=NOZPAR(IL+1,IRANGC)
             ELSE
               IHIGH=ILOW+4*(ICPACK+1-JTRON)-1
               IF (IHIGH.LE.ILOW) IHIGH=ILOW+3
             ENDIF     
C
             DO 3201 J=ILOW,IHIGH
             IIND=IIND+1
             ICHAUX(IIND)=KCHAMP(J)
 3201        CONTINUE
C
             DO 3202 J=1,ISTRIA
             KVALCO(IDECAL+INMOCC+J)=ICHAUX(J)
 3202        CONTINUE 
C
            ELSE
C
              DO 321 J=1,IDIMNC
              KVALCO(IDECAL+INMOCC+J)=KCHAMP(J)
  321         CONTINUE
C
            ENDIF
C
          ENDIF
C
        ENDIF
C
        KVALCO(3)=INBITS
C
        IF (LLMLAM) THEN
           KLONGD=IDECAL+INMOCC+ISTRIA
        ELSE   
           KLONGD=IDECAL+INMOCC+IDIMNC
        ENDIF
C
      ENDIF
C
      KVALCO(1)=IVALC1
      KVALCO(2)=IVALC2
C**
C    10.  -  PHASE TERMINALE : MESSAGERIE, AVEC "ABORT" EVENTUEL,
C            VIA LE SOUS-PROGRAMME "FAIPAR" .
C-----------------------------------------------------------------------
C
 1001 CONTINUE
      LLFATA=LLMOER (KREP,KRANG)
C
      IF (LFAMOP.OR.LLFATA) THEN
        INIMES=2
        CLNSPR='FANDAI'
        INUMER=JPNIIL
C
        WRITE (UNIT=CLMESS,FMT='(''KREP='',I4,'', KRANG='',I4,
     S         '', CDNOMA='''''',A,'''''', LDCOSP= '',L1,
     S         '', KLONGD='',I8)')
     S     KREP, KRANG, CDNOMA, LDCOSP, KLONGD
        CALL FAIPAR (INUMER,INIMES,KREP,.FALSE.,CLMESS,CLNSPR,
     S               CDNOMA,.FALSE.)
      ENDIF
C
      RETURN
      END
