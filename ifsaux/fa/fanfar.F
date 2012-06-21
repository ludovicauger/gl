      SUBROUTINE FANFAR ( KREP, KRANG, CDPREF, KNIVAU, CDSUFF, CDNOMA,
     S                    KB1PAR, KLPRFU, KLSUFU, KLNOMU )
CBIB * copy  FACOM0
#include "facom0.h"
C****
C        Sous-programme INTERNE du logiciel de Fichiers ARPEGE:
C     fabrication d'un nom article devant contenir un champ horizontal.
C              (Nom a Fabriquer pour un ARticle)
C**
C    Arguments : KREP   (Sortie) ==> Code-reponse du sous-programme;
C                KRANG  (Entree) ==> Rang de l'unite logique;
C                CDPREF (Entree) ==> Prefixe eventuel du nom d'article;
C                KNIVAU (Entree) ==> Niveau vertical eventuel;
C                CDSUFF (Entree) ==> Suffixe eventuel du nom d'article;
C                CDNOMA (Sortie) ==> Nom d'article;
C    ( Tableau ) KB1PAR (Sortie) ==> 3 elements du "Bloc 1" des
C                                    interfaces GRIB concernes par la
C                                    coordonnee et le niveau verticaux;
C                KLPRFU (Sortie) ==> Longueur utile du prefixe;
C                KLSUFU (Sortie) ==> Longueur utile du suffixe;
C                KLNOMU (Sortie) ==> Longueur utile du nom d'article.
C*
C       En mode multi-taches, il doit y avoir verrouillage du fichier
C     concerne avant l'appel au sous-programme.
C
CBIB * copy  FACOM1
#include "facomp.h"
#include "facom1.h"
C
      INTEGER KREP, KRANG, KNIVAU, KLPRFU, KLSUFU, KLNOMU
      INTEGER KB1PAR (3)
C
      CHARACTER CDPREF*(*), CDSUFF*(*), CDNOMA*(*), CLAUXI*(JPXNOM)
C
      INTEGER ILPREF, ILSUFF, ILCDNO, ILPRFU, ILSUFU, J, INCHIF, INIMES
      INTEGER INUMER, ILACTI, ILNOMA, ILAUXI
C
CBIB * copy  FACOM2
#include "facom2.h"
C**
C     1.  -  CONTROLES DES PARAMETRES D'APPEL, INITIALISATIONS.
C-----------------------------------------------------------------------
C
      ILPREF=LEN (CDPREF)
      ILSUFF=LEN (CDSUFF)
      ILCDNO=LEN (CDNOMA)
      ILPRFU=MAX0 (0,ILPREF)
      ILSUFU=MAX0 (0,ILSUFF)
      KLNOMU=MAX0 (0,ILCDNO)
C
      IF (KRANG.LE.0.OR.KRANG.GT.JPNXFA) THEN
        KREP=-66
        GOTO 1001
      ENDIF
C
      IF (ILCDNO.LE.0.OR.ILCDNO.GT.NCPCAD) THEN
        KREP=-66
        GOTO 1001
      ELSEIF (MIN0 (ILPREF,ILSUFF).LE.0) THEN
        KREP=-65
        GOTO 1001
      ELSEIF (CDPREF.EQ.' '.OR.CDSUFF.EQ.' ') THEN
        KREP=-86
        GOTO 1001
      ENDIF
C
C       Decompte du nombre de caracteres utiles dans prefixe et suffixe.
C
      DO 103 J=ILPREF,1,-1
C
      IF (CDPREF(J:J).NE.' ') THEN
        ILPRFU=J
        GOTO 104
      ENDIF
C
  103 CONTINUE
C
      KREP=-66
      GOTO 1001
C
  104 CONTINUE
C
      IF (ILPRFU.GT.JPXPRF) THEN
        KREP=-87
        GOTO 1001
      ENDIF
C
      DO 105 J=ILSUFF,1,-1
C
      IF (CDSUFF(J:J).NE.' ') THEN
        ILSUFU=J
        GOTO 106
      ENDIF
C
  105 CONTINUE
C
      KREP=-66
      GOTO 1001
C
  106 CONTINUE
C**
C     2.  -  DIFFERENTS CAS, SELON LE PREFIXE.
C-----------------------------------------------------------------------
C
      IF (CDPREF.EQ.'S') THEN
C
C        Champ sur un niveau hybride.
C
        IF (KNIVAU.LT.0.OR.KNIVAU.GT.NNIVER(NUCADR(KRANG))) THEN
          KREP=-64
          GOTO 1001
        ELSE
          KB1PAR(1)=109
          KB1PAR(2)=0
          KB1PAR(3)=KNIVAU
          INCHIF=3
          WRITE (UNIT=CDNOMA(ILPRFU+1:),FMT='(I3.3)') KNIVAU
        ENDIF
C
      ELSEIF (CDPREF.EQ.'P') THEN
C
C        Champ sur un niveau isobare.
C
        IF (KNIVAU.LE.0.OR.KNIVAU.GT.MPRESX) THEN
          KREP=-64
          GOTO 1001
        ELSE
          KB1PAR(1)=100
          KB1PAR(2)=0
          KB1PAR(3)=MOD (KNIVAU,MPRESX)
          INCHIF=5
          WRITE (UNIT=CDNOMA(ILPRFU+1:),FMT='(I5.5)') KNIVAU
        ENDIF
C
      ELSEIF (CDPREF.EQ.'H') THEN
C
C        Champ sur un niveau iso-altitude (au-dessus du relief)
C
        IF (KNIVAU.LT.0.OR.KNIVAU.GE.MALTIX) THEN
          KREP=-64
          GOTO 1001
        ELSE
          KB1PAR(1)=105
          KB1PAR(2)=0
          KB1PAR(3)=KNIVAU
          INCHIF=5
          WRITE (UNIT=CDNOMA(ILPRFU+1:),FMT='(I5.5)') KNIVAU
        ENDIF
C
      ELSEIF (CDPREF.EQ.'V') THEN
C
C        Champ sur un niveau iso-tourbillon potentiel
C
        IF (KNIVAU.LT.0.OR.KNIVAU.GE.MPOTVX) THEN
          KREP=-64
          GOTO 1001
        ELSE
          KB1PAR(1)=100
          KB1PAR(2)=0
          KB1PAR(3)=KNIVAU
          INCHIF=3
          WRITE (UNIT=CDNOMA(ILPRFU+1:),FMT='(I3.3)') KNIVAU
        ENDIF
C
      ELSEIF (CDPREF.EQ.'T') THEN
C
C        Champ sur un niveau iso-temperature potentielle
C
        IF (KNIVAU.LT.0.OR.KNIVAU.GE.MTETAX) THEN
          KREP=-64
          GOTO 1001
        ELSE
          KB1PAR(1)=100
          KB1PAR(2)=0
          KB1PAR(3)=KNIVAU
          INCHIF=3
          WRITE (UNIT=CDNOMA(ILPRFU+1:),FMT='(I3.3)') KNIVAU
        ENDIF
C
      ELSE
C
C        Autre categorie de champ que ceux ci-dessus... niveau ignore.
C
        IF (CDPREF.EQ.'SURF') THEN
          KB1PAR(1)=1
        ELSEIF (CDPREF.EQ.'JET') THEN
          KB1PAR(1)=6
        ELSEIF (CDPREF.EQ.'TROPO') THEN
          KB1PAR(1)=7
        ELSEIF (CDPREF.EQ.'MER') THEN
          KB1PAR(1)=102
        ELSE
          KB1PAR(1)=200
        ENDIF
C
        KB1PAR(2)=0
        KB1PAR(3)=0
        INCHIF=0
      ENDIF
C
      ILSUFU=MIN0 (ILCDNO-ILPRFU-INCHIF,ILSUFU)
      KLNOMU=ILPRFU+INCHIF+ILSUFU
C
      IF (INCHIF.NE.0) THEN
        WRITE (UNIT=CLNOMA,FMT='(I8.8)') KNIVAU
        CDNOMA=CDPREF(1:ILPRFU)//CLNOMA(9-INCHIF:8)//CDSUFF(1:ILSUFU)
      ELSE
        CDNOMA=CDPREF(1:ILPRFU)//CDSUFF(1:ILSUFU)
      ENDIF
C
      IF (CDNOMA.EQ.CPCACH.OR.CDNOMA.EQ.CPCADI.OR.CDNOMA.EQ.CPCAFS.OR.
     S    CDNOMA.EQ.CPCARP.OR.CDNOMA.EQ.CPDATE.OR.
     S    CDNOMA.EQ.CIDENT(KRANG)) THEN
        KREP=-111
        GOTO 1001
      ENDIF
C
      KREP=0
C**
C    10.  -  PHASE TERMINALE : MESSAGERIE EVENTUELLE,
C            VIA LE SOUS-PROGRAMME "FAIPAR" .
C-----------------------------------------------------------------------
C
 1001 CONTINUE
      KLPRFU=ILPRFU
      KLSUFU=ILSUFU
      LLFATA=LLMOER (KREP,KRANG)
C
      IF (LFAMOP.OR.LLFATA) THEN
        INIMES=2
        CLNSPR='FANFAR'
        INUMER=JPNIIL
C
        IF (ILPRFU.GE.1) THEN
          ILACTI=MIN0 (ILPRFU,NCPCAD)
          CLACTI(1:ILACTI)=CDPREF(1:ILACTI)
        ELSE
          ILACTI=8
          CLACTI(1:ILACTI)=CHAINC(:ILACTI)
        ENDIF
C
        IF (ILSUFU.GE.1) THEN
          ILNOMA=MIN0 (ILSUFU,NCPCAD)
          CLNOMA(1:ILNOMA)=CDSUFF(1:ILNOMA)
        ELSE
          ILNOMA=8
          CLNOMA(1:ILNOMA)=CHAINC(:ILNOMA)
        ENDIF
C
        IF (KLNOMU.GE.1) THEN
          ILAUXI=MIN0 (KLNOMU,LEN(CLAUXI))
          CLAUXI(1:ILAUXI)=CDNOMA(1:ILAUXI)
        ELSE
          ILAUXI=8
          CLAUXI(1:ILAUXI)=CHAINC(:ILAUXI)
        ENDIF
C
        WRITE (UNIT=CLMESS,FMT='(''ARGUMENTS='',2(I4,'', ''),'''''''',A,
     S         '''''','',I6,'', '''''',A,'''''',  '''''',A,'''''''',
     S         2('','',I4),'','',I6,3('','',I3))')
     S     KREP,KRANG,CLACTI(1:ILACTI),KNIVAU,CLNOMA(1:ILNOMA),
     S     CLAUXI(1:ILAUXI),KB1PAR,KLPRFU,KLSUFU,KLNOMU
        CALL FAIPAR (INUMER,INIMES,KREP,.FALSE.,CLMESS,CLNSPR,
     S               CLACTI(1:ILACTI),.FALSE.)
      ENDIF
C
      RETURN
      END





