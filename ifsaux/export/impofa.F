      PROGRAM IMPOFA
C****
C     Programme *IMPOFA* - Realisation d'une version import d'un
C     "Fichier ARPEGE" (ou ALADIN) pour un systeme avec meme nombre
C     de bits et de caracteres par mot machine, et la meme configu-
C     ration de LFI en termes de longueur d'article elementaire
C     et de nombre maximum de caracteres par nom d'article
C     (memes JPLARD et JPNCPN).
C
C     VERSION SIMPLIFIEE SUPPOSANT UNE HOMOGENEITE "ENDIAN", AINSI
C     QUE DE REPRESENTATION DES ENTIERS (POSITIFS) ET DES CARACTERES.
C
C     Ce programme comporte donc des raccourcis, en attendant de pouvoir
C     disposer d'outils plus generaux au niveau LFI.
C
C     Auteur: Jean Clochard, METEO FRANCE, SCEM/TTI/DAO, Mai 1997.
C
C     Modifications:
C
C     02/06/97, Jean Clochard.
C
C              -Prise en compte du facteur multiplicatif;
C              -Les dates LFI du fichier d'entree sont reportees
C               dans le fichier de sortie;
C              -Import effectif dans le cas ieee_dp->cray.
C
C     17/07/97, Jean Clochard.
C
C              -Possibilite de modifier le facteur multiplicatif.
C               (en ne tenant pas compte de celui du fichier d'entree)
C
C     20/01/99, D. PARADIS  - Introduction d'un facteur multiplicatif
C                             pour le fichier d'entree.
C
C     08/06/00, D. PARADIS  - Correction automatique du type de representation
C                             d'un champ pour les champs spectraux non codes
C                             (le type etait mis a 0 alors qu'il aurait du etre
C                              a 1 dans d'anciens fichiers Aladin)
C
      IMPLICIT NONE
#include "facomp.h"
C
#include "lficom0.h"
#ifndef f77
#include "precision.h"
#endif
C
      INTEGER JPISE0, JPISE1, JPISE2, JPISE3, JPISE4, JPRSE2, JPRSE3
      INTEGER JPLENP, JPXHYB, JPDFOU, JPXRDP, JPXYZ1, JPXYZ2, JPXVLC
      INTEGER JPXYZ3
C
      PARAMETER ( JPISE0=2, JPISE1=200, JPISE2=22, JPISE3=2 )
      PARAMETER ( JPISE4=42, JPRSE2=10+2*(1+JPXNIV), JPRSE3=2 )
      PARAMETER ( JPLENP=1, JPXHYB=2*(1+JPXNIV), JPXRDP=JPXPAH+JPXIND )
      PARAMETER ( JPXYZ1=(JPXRDP*(JPXRDP/JPXHYB)+JPXHYB*(JPXHYB/JPXRDP))
     S                   /((JPXRDP/JPXHYB)+(JPXHYB/JPXRDP)) )
      PARAMETER ( JPXYZ2=(JPXGEO*(JPXGEO/JPLDAT)+JPLDAT*(JPLDAT/JPXGEO))
     S                   /((JPXGEO/JPLDAT)+(JPLDAT/JPXGEO)) )
      PARAMETER ( JPDFOU=(JPXYZ1*(JPXYZ1/JPXYZ2)+JPXYZ2*(JPXYZ2/JPXYZ1))
     S                   /((JPXYZ1/JPXYZ2)+(JPXYZ2/JPXYZ1)) )
      PARAMETER ( JPXYZ3=2+JPXCHA )
      PARAMETER ( JPXVLC=(JPXYZ3*(JPXYZ3/JPLARX)+JPLARX*(JPLARX/JPXYZ3))
     S                   /((JPXYZ3/JPLARX)+(JPLARX/JPXYZ3)) )
C
#include "lficom1.h"
C
      CHARACTER CLNOME*(JPLFTX), CLSTTE*7, CLFOCV*8
      CHARACTER CLNOMS*(JPLFTX), CLSTTF*6, CLOPER*1, CLSTTS*7
      CHARACTER*(JPNCPN) CLNOMC, CLNOMA
      CHARACTER*10 CLTYPE, CLTYPA, CLTYPL
C
#ifndef f77
      INTEGER (KIND=JPDBLE) IFOURT (JPDFOU), IVALCO (JPXVLC)
#else
      INTEGER IFOURT (JPDFOU), IVALCO (JPXVLC)
#endif
      INTEGER IOPTIO, IREP, INUMEE, INUMES, INIMES, IFACTM, IFACTE
      INTEGER IRANG, J, INBARP, INBART, INALDO, ILOTOT, IPOSFI, ILOREC
      INTEGER ILONGA, IPOSEX, ITYPCO, INTROU, INARES, INAMAX, ILONGX
      INTEGER IDATEF (JPLDAT), INATUR, ILDESC, ILUTEC, IAUXIL, INBIMO
      INTEGER ILNONC, ILGRIB, ISEC0 (JPISE0), ISEC1 (JPISE1)
      INTEGER ISEC2 (JPISE2), ISEC3 (JPISE3), ISEC4(JPISE4), IWORD
      INTEGER INPAHE, INIVER, IREPON, ITYPCV, IBITOF, ILONCV
      INTEGER IEG2CRAY, INBPDG, ICOMPT
C
      LOGICAL LLNOMM, LLERFA, LLIMST, LLAVAN, LLBLOC, LLCOSP, LLMLAM
      LOGICAL LLOUVR
C
      REAL ZFOURT (JPDFOU), ZVALCO (JPXVLC)
      REAL ZFOUR2 (JPDFOU), ZVALC2 (JPXVLC)
      REAL ZSEC2 (JPRSE2), ZSEC3 (JPRSE3), ZSEC4 (JPLENP)
C
      EQUIVALENCE ( IVALCO, ZVALCO )
C
#include "lficom2.h"
C**
C     1.  -  INITIALISATIONS ET CONTROLES.
C-----------------------------------------------------------------------
C
#ifdef ieee
      CLTYPL='ieee_dp'
#else
      CLTYPL='cray'
#endif
C
      READ (UNIT=*,FMT=*) CLTYPE, CLNOME, CLNOMS, INIMES, IFACTM, IFACTE
C
      INBIMO=JPNBIM
      LLBLOC=.FALSE.
      INUMEE=1
      INUMES=2
      INBARP=1
      LLNOMM=.TRUE.
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      CLSTTE='OLD'
      CLSTTS='NEW'
      CLSTTF='KEEP'
      LLAVAN=.TRUE.
      IPOSFI=0
      CLNOMC='export'//CLTYPE
C
      CLOPER='L'
C
      IF (CLTYPE.EQ.'local') THEN
        CLTYPA=CLTYPL
      ELSE
        CLTYPA=CLTYPE
      ENDIF
C
#ifndef ieee
        IOPTIO=1
C
        CALL ASNCTL ('NEWLOCAL',IOPTIO,IREP)
C
        IF (IREP.NE.0) THEN
          WRITE (UNIT=CLMESS,FMT='(''***** Erreur ASNCTL numero'',I6,
     S           '' *****'')') IREP
          IREP=0
          GOTO 1001
        ENDIF
C
#endif
      IAUXIL=INDEX (CLTYPE,'_dp')
C
      IF (IAUXIL.EQ.0) THEN
        ILUTEC=INDEX (CLTYPE//' ',' ')-1
      ELSE
        ILUTEC=IAUXIL-1
      ENDIF
C
      ITYPCV=8
      IBITOF=0
C
C       Prise en compte du facteur multiplicatif du fichier d'entree
C     "IFACTE" prealablement a l'ouverture de ce fichier.
C
      CALL LFIAFM (IREP, INUMEE, IFACTE)
C
C       Ouverture du fichier a importer via LFI, qui ne permet pas
C       de controler, a ce niveau du moins, que le fichier est
C       un "Fichier ARPEGE/ALADIN". Raccourci oblige...
C
      CALL LFIOUV (IREP,INUMEE,LLNOMM,CLNOME,CLSTTE,LLERFA,LLIMST,
     S             INIMES,INBARP,INBART)
C
      IF (IFACTM.EQ.0) THEN
C
C       On recupere le "facteur multiplicatif" du fichier, en vue
C       d'utiliser le meme pour le fichier en sortie, et aussi
C       pour le forcage final des dates LFI du fichier d'entree.
C       C'est a priori le fonctionnement par defaut.
C
        CALL LFIOFM (IREP,INUMEE,IFACTM,LLOUVR)
C
      ENDIF
C
C       Ouverture du fichier resultat via LFI.
C
      CALL LFIAFM (IREP,INUMES,IFACTM)
C
      INBARP=INBART
      CALL LFIOUV (IREP,INUMES,LLNOMM,CLNOMS,CLSTTS,LLERFA,LLIMST,
     S             INIMES,INBARP,INBART)
C
C     Preparation du debut du fichier resultat:
C     nombre d'articles logiques utiles, taille maximum d'un article
C     logique de donnees.
C
      CALL LFINAF (IREP,INUMEE,INALDO,INTROU,INARES,INAMAX)
C
      CALL LFIPOS (IREP,INUMEE)
      ILONGX=0
C
      DO 111 J=1,INALDO
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
      IF (J.EQ.1) IPOSFI=IPOSEX-1
      ILONGX=MAX (ILONGA,ILONGX)
  111 CONTINUE
C
      IF (ILONGX.GT.JPXVLC) THEN
        IREP=-16
        GOTO 1001
      ENDIF
C**
C     2.  -  TRAITEMENT DES ARTICLES DE DONNEES.
C-----------------------------------------------------------------------
C
C-----------------------------------------------------------------------
C     Il est clair que pour cette partie on est completement specifique
C     a un type d'utilisation de fichier LFI.
C-----------------------------------------------------------------------
C*
C     2.1 -  ARTICLES DU "CADRE".
C-----------------------------------------------------------------------
C
      CALL LFIPOS (IREP,INUMEE)
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) THEN
        GOTO 901
      ELSEIF (CLNOMA.NE.CPCADI.OR.ILONGA.NE.JPCADI) THEN
        GOTO 911
      ENDIF
C
      CALL LFILEC (IREP,INUMEE,CLNOMA,IFOURT,ILONGA)
      INPAHE=(1+IFOURT(2))/2
      INIVER=IFOURT(4)
      LLMLAM=IFOURT(5).LT.0
C
C Dans le cas Aladin, on memorise le nombre de pts de grille INBPDG
C (pour une eventuelle correction du type de champ ulterieure)
C
      IF(LLMLAM) INBPDG=IFOURT(2)*IFOURT(3)
      CALL LFIECR (IREP,INUMES,CLNOMA,IFOURT,ILONGA)
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) THEN
        GOTO 901
      ELSEIF (CLNOMA.NE.CPCAFS.OR.ILONGA.NE.JPCAFS) THEN
        GOTO 911
      ENDIF
C
      CALL LFILEC (IREP,INUMEE,CLNOMA,ZFOURT,ILONGA)
C
      IF (CLTYPA.NE.CLTYPL) THEN
C
C           CONVERSION de ZFOURT(1:ILONGA)
#ifdef ieee
C           par une bibliotheque du NCAR.
C
        CALL CTODPF(ZFOURT(1:ILONGA),ZFOUR2(1:ILONGA),ILONGA)
#else
C           par fonction CRAY.
C
        CLFOCV='IEG2CRAY'
        ILONCV=ILONGA
        IREPON=IEG2CRAY (ITYPCV,ILONCV,ZFOURT,IBITOF,ZFOUR2)
C
        IF (IREPON.NE.0) GOTO 907
#endif
C
        DO 211 J=1,ILONGA
        ZFOURT(J)=ZFOUR2(J)
  211   CONTINUE
C
      ENDIF
C
      CALL LFIECR (IREP,INUMES,CLNOMA,ZFOURT,ILONGA)
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) THEN
        GOTO 901
      ELSEIF (CLNOMA.NE.CPCARP.OR.
     S        (.NOT.LLMLAM.AND.ILONGA.NE.(INPAHE*2))) THEN
        GOTO 911
      ENDIF
C
      CALL LFILEC (IREP,INUMEE,CLNOMA,IFOURT,ILONGA)
      CALL LFIECR (IREP,INUMES,CLNOMA,IFOURT,ILONGA)
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) THEN
        GOTO 901
      ELSEIF (CLNOMA.NE.CPCASL.OR.
     S        (.NOT.LLMLAM.AND.ILONGA.NE.INPAHE)) THEN
        GOTO 911
      ENDIF
C
      CALL LFILEC (IREP,INUMEE,CLNOMA,ZFOURT,ILONGA)
C
      IF (CLTYPA.NE.CLTYPL) THEN
C
C           CONVERSION de ZFOURT(1:ILONGA)
#ifdef ieee
C           par une biblio du NCAR.
C
        CALL CTODPF(ZFOURT(1:ILONGA),ZFOUR2(1:ILONGA),ILONGA)
#else
C           par fonction CRAY.
C
        CLFOCV='IEG2CRAY'
        ILONCV=ILONGA
        IREPON=IEG2CRAY (ITYPCV,ILONCV,ZFOURT,IBITOF,ZFOUR2)
C
        IF (IREPON.NE.0) GOTO 907
#endif
C
        DO 212 J=1,ILONGA
        ZFOURT(J)=ZFOUR2(J)
  212   CONTINUE
C
      ENDIF
C
      CALL LFIECR (IREP,INUMES,CLNOMA,ZFOURT,ILONGA)
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) THEN
        GOTO 901
      ELSEIF (CLNOMA.NE.CPCACH.OR.ILONGA.NE.(1+(INIVER+1)*2)) THEN
        GOTO 911
      ENDIF
C
      CALL LFILEC (IREP,INUMEE,CLNOMA,ZFOURT,ILONGA)
C
      IF (CLTYPA.NE.CLTYPL) THEN
C
C           CONVERSION de ZFOURT(1:ILONGA)
#ifdef ieee
C           par une biblio du NCAR.
C
        CALL CTODPF(ZFOURT(1:ILONGA),ZFOUR2(1:ILONGA),ILONGA)
#else
C           par fonction CRAY.
C
        CLFOCV='IEG2CRAY'
        ILONCV=ILONGA
        IREPON=IEG2CRAY (ITYPCV,ILONCV,ZFOURT,IBITOF,ZFOUR2)
C
        IF (IREPON.NE.0) GOTO 907
#endif
C
        DO 213 J=1,ILONGA
        ZFOURT(J)=ZFOUR2(J)
  213   CONTINUE
C
      ENDIF
C
      CALL LFIECR (IREP,INUMES,CLNOMA,ZFOURT,ILONGA)
      IPOSFI=IPOSFI+ILONGA
C*
C     2.2 -  ARTICLE DONT LE NOM SERT D'IDENTIFIANT.
C-----------------------------------------------------------------------
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) THEN
        GOTO 901
      ELSEIF (ILONGA.NE.1) THEN
        GOTO 911
      ENDIF
C
      IFOURT(1)=ILONGA
      CALL LFIECR (IREP,INUMES,CLNOMA,IFOURT,ILONGA)
      IPOSFI=IPOSFI+ILONGA
C*
C     2.3 -  ARTICLE CONTENANT LA DATE.
C-----------------------------------------------------------------------
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) THEN
        GOTO 901
      ELSEIF (CLNOMA.NE.CPDATE.OR.ILONGA.NE.JPLDAT) THEN
        GOTO 911
      ENDIF
C
      CALL LFILEC (IREP,INUMEE,CLNOMA,IFOURT,ILONGA)
      CALL LFIECR (IREP,INUMES,CLNOMA,IFOURT,ILONGA)
      IPOSFI=IPOSFI+ILONGA
C*
C     2.4 -  AUTRES ARTICLES, SUPPOSES DE LA FORME "CHAMP".
C-----------------------------------------------------------------------
C
      ICOMPT=0
  241 CONTINUE
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.EQ.0) THEN
        GOTO 300
      ELSEIF (ILONGA.GT.JPXVLC) THEN
        GOTO 902
      ENDIF
C
      CALL LFILEC (IREP,INUMEE,CLNOMA,IVALCO,ILONGA)
C
C        Un article champ commence toujours par 2 descripteurs entiers:
C
C        -le type de codage (0 a 2);
C        -la nature du champ (0=point de grille, 1=spectral).
C
C     Nota: cette convention a ete mise a mal dans le cas ALADIN,
C           ou on a eu (0,0) pour des coefficients spectraux sans codage.
C           Ceci est maintenant automatiquement corrige ci-apres:
C
      ITYPCO=IVALCO(1)
      INATUR=IVALCO(2)
C Correction evoquee dans le nota ci-dessus:
C Le test utilise le nombre de pts de grille (INBPDG) plutot que le nombre
C de coeff spectraux (IFOURT(ILONGA) dans le 3ieme LFILEC) pour
C detecter un champ spectral car la partie du cadre qui contient
C IFOURT(ILONGA) n'etait pas correctement definie au debut de
C l'utilisation de FA pour Aladin (risque de valeur indefinie).
C
      IF (LLMLAM.AND.(ITYPCO.EQ.0).AND.(INATUR.EQ.0)
     S    .AND.(INBPDG.NE.ILONGA-2)) THEN
        IVALCO(2)=1
        ICOMPT=ICOMPT+1
      ENDIF
C
C     WRITE (UNIT=CLMESS,FMT='('' impofa - IVALCO='',I2,'', INATUR='',
C    S       I2)') ITYPCO, INATUR
C     CALL REMARK2 (CLMESS(2:80))
C
      IF (ITYPCO.LT.0.OR.ITYPCO.GT.2.OR.INATUR.LT.0.OR.INATUR.GT.1.OR.
     S    (ITYPCO.GT.0.AND.INATUR.EQ.1.AND.IVALCO(4).LT.0)) THEN
C
C        Cet article n'est pas de la forme "champ"...
C     on essaie de le traiter -par defaut- en type reel.
C
      IF (CLTYPA.NE.CLTYPL) THEN
C
C           CONVERSION de ZFOURT(1:ILONGA)
#ifdef ieee
C           par une biblio du NCAR.
C
        CALL CTODPF(ZFOURT(1:ILONGA),ZFOUR2(1:ILONGA),ILONGA)
#else
C           par fonction CRAY.
C
        CLFOCV='IEG2CRAY'
        ILONCV=ILONGA
        IREPON=IEG2CRAY (ITYPCV,ILONCV,ZFOURT,IBITOF,ZFOUR2)
C
        IF (IREPON.NE.0) GOTO 907
#endif
C
          DO 242 J=1,ILONGA
          ZVALCO(J)=ZVALC2(J)
  242     CONTINUE
C
        ENDIF
C
        CALL LFIECR (IREP,INUMES,CLNOMA,ZVALCO,ILONGA)
C
      ELSEIF (ITYPCO.EQ.0) THEN
C
C        Champ non code, en fait: 2 entiers, et le reste en reels.
C
        IF (CLTYPA.NE.CLTYPL) THEN
C
C           CONVERSION de ZVALCO(3:ILONGA)
#ifdef ieee
C           par une biblio du NCAR.
C
          CALL CTODPF(ZVALCO(3:ILONGA),ZVALC2(3:ILONGA),ILONGA-2)
#else
C           par fonction CRAY.
C
          CLFOCV='IEG2CRAY'
          ILONCV=ILONGA-2
          IREPON=IEG2CRAY (ITYPCV,ILONCV,ZVALCO(3),IBITOF,ZVALC2(3))
C
          IF (IREPON.NE.0) GOTO 907
#endif
C
          DO 243 J=3,ILONGA
          ZVALCO(J)=ZVALC2(J)
  243     CONTINUE
C
        ENDIF
C
        CALL LFIECR (IREP,INUMES,CLNOMA,ZVALCO,ILONGA)
C
      ELSEIF (ITYPCO.EQ.1) THEN
C
C        Champ code en GRIB standard (cas inhabituel).
C
C        Format: 3/5 entiers (pdg/csp), puis une chaine GRIB (nombre
C                pair d'octets, avec bourrage sur une frontiere de mot)
C
C        Il n'y a en fait rien a faire dans ce cas: recopie simple.
C
        CALL LFIECR (IREP,INUMES,CLNOMA,IVALCO,ILONGA)
C
      ELSEIF (ITYPCO.EQ.2) THEN
C
C        Champ code en GRIB "amende" (cas le plus courant).
C
C        Format: 3/5 entiers (pdg/csp), puis 2 reels ,
C                puis une chaine GRIB (nombre pair d'octets, avec
C                                    bourrage sur une frontiere de mot)
C                + dans le cas spectral d'autres reels.
C                  (sous-troncature non compactee)
C
        LLCOSP=INATUR.EQ.1
        ILDESC=3+2*INATUR        
C
        IF (CLTYPA.NE.CLTYPL) THEN
C
C           CONVERSION de ZVALCO(ILDESC+1:ILDESC+2)
#ifdef ieee
C           par une biblio du NCAR.
C
          CALL CTODPF(ZVALCO(ILDESC+1:ILDESC+2),
     S                ZVALC2(ILDESC+1:ILDESC+2),2)
#else
C           par fonction CRAY.
C
          CLFOCV='IEG2CRAY'
          ILONCV=2
          IREPON=IEG2CRAY (ITYPCV,ILONCV,ZVALCO(ILDESC+1),IBITOF,
     S                     ZVALC2(ILDESC+1))
C
          IF (IREPON.NE.0) GOTO 907
#endif
C
          DO 244 J=1,2
          ZVALCO(ILDESC+J)=ZVALC2(ILDESC+J)
  244     CONTINUE
C
        ENDIF
C
        ILDESC=ILDESC+2
C
        IREP=0
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,ZSEC4,
     S               JPLENP,IVALCO(ILDESC+1),ILONGA-ILDESC,IWORD,
     S               CLOPER,IREP)
C
        ILGRIB=ISEC0(1)*8
        ILGRIB=JPNBIM*(1+(ILGRIB-1)/JPNBIM)
        ILNONC=ILONGA-ILDESC-ILGRIB/JPNBIM
C
C       PRINT *,ILONGA,ILDESC,ILGRIB,ILNONC
C
        IF (LLCOSP) THEN
C
          IF (CLTYPA.NE.CLTYPL) THEN
C
C           CONVERSION de ZVALCO(ILONGA-ILNONC+1:ILONGA)
#ifdef ieee
C           par une biblio du NCAR.
C
            CALL CTODPF(ZVALCO(ILONGA-ILNONC+1:ILONGA),
     S                  ZVALC2(ILONGA-ILNONC+1:ILONGA),ILNONC)
C
#else
C           par fonction CRAY.
C
            CLFOCV='IEG2CRAY'
            ILONCV=ILNONC
            IREPON=IEG2CRAY (ITYPCV,ILONCV,ZVALCO(ILONGA-ILNONC+1),
     S                       IBITOF,ZVALC2(ILONGA-ILNONC+1))
C
            IF (IREPON.NE.0) GOTO 907
#endif
C
            DO 245 J=1,ILNONC
            ZVALCO(ILONGA-ILNONC+J)=ZVALC2(ILONGA-ILNONC+J)
  245       CONTINUE
C
          ENDIF
C
        ENDIF
C
        CALL LFIECR (IREP,INUMES,CLNOMA,ZVALCO,ILONGA)
C
      ENDIF
C
      IPOSFI=IPOSFI+ILONGA
C
      GOTO 241
C**
C     3.  -  TRAITEMENT FINAL.
C-----------------------------------------------------------------------
C
  300 CONTINUE
C*
C     3.1 -  FERMETURE DU FICHIER RESULTAT.
C-----------------------------------------------------------------------
C
      CALL LFIFER (IREP,INUMES,CLSTTF)
C*
C     3.2 -  LES DATES LFI SONT FORCEES A CELLES DU FICHIER D'ENTREE.
C-----------------------------------------------------------------------
C
C               On rouvre le fichier resultat.
C
      ILOREC=JPRECL*IFACTM
      ILONGA=JPLARD*IFACTM
C
      OPEN (UNIT=INUMES,FILE=CLNOMS,STATUS='OLD',ACCESS='DIRECT',
     S      FORM='UNFORMATTED',RECL=ILOREC)
C
C               On relit le premier article du fichier.
C
      READ (UNIT=INUMES,REC=1) (IVALCO(J),J=1,ILONGA)
C
C               On recopie les dates figurant dans le fichier d'entree.
C
      CALL LFINUM (INUMEE,IRANG)
C
      IVALCO(JPDCRE)=MDES1D(IXM(JPDCRE,IRANG))
      IVALCO(JPHCRE)=MDES1D(IXM(JPHCRE,IRANG))
      IVALCO(JPDDMG)=MDES1D(IXM(JPDDMG,IRANG))
      IVALCO(JPHDMG)=MDES1D(IXM(JPHDMG,IRANG))
      IVALCO(JPDMNG)=MDES1D(IXM(JPDMNG,IRANG))
      IVALCO(JPHMNG)=MDES1D(IXM(JPHMNG,IRANG))
C
C         On reecrit le premier article du fichier, puis on referme.
C
      WRITE (UNIT=INUMES,REC=1) (IVALCO(J),J=1,ILONGA)
C
      CLOSE (UNIT=INUMES,STATUS=CLSTTF)
C
      WRITE (UNIT=*,FMT=9001)
      WRITE (UNIT=*,FMT=9010)
      WRITE (UNIT=*,FMT=9020)
      WRITE (UNIT=*,FMT=9030)
      WRITE (UNIT=*,FMT=9020)
      WRITE (UNIT=*,FMT=9040)
     S    'CREATION du FICHIER (Premiere Ouverture)',
     S    IVALCO(JPDCRE), IVALCO(JPHCRE)
      WRITE (UNIT=*,FMT=9020)
      WRITE (UNIT=*,FMT=9040)
     S    'Premiere Modification "NON GARANTIE"',
     S    IVALCO(JPDDMG), IVALCO(JPHDMG)
      WRITE (UNIT=*,FMT=9020)
      WRITE (UNIT=*,FMT=9040)
     S    'Derniere FERMETURE apres Modification',
     S    IVALCO(JPDMNG), IVALCO(JPHMNG)
      WRITE (UNIT=*,FMT=9020)
      IF (LLMLAM.AND.(ICOMPT.GT.0)) THEN
        WRITE (UNIT=*,FMT=9050) ICOMPT
        WRITE (UNIT=*,FMT=9020)
      ENDIF
      WRITE (UNIT=*,FMT=9010)
      WRITE (UNIT=*,FMT=9001)
C*
C     3.3 -  FERMETURE DU FICHIER D'ENTREE.
C-----------------------------------------------------------------------
C
      CALL LFIFER (IREP,INUMEE,CLSTTF)
C
      STOP
C**
C     8.  - CI-DESSOUS, ETIQUETTES DE BRANCHEMENT SI ERREUR ECRINT/CHA.
C-----------------------------------------------------------------------
C
  801 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECRINT numero'',I6,
     S           '' *****'')') IREP
      IREP=0
      GOTO 1001
C
  802 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECRCHA numero'',I6,
     S           '' *****'')') IREP
      IREP=0
      GOTO 1001
C
  803 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECREAL numero'',I6,
     S           '' *****'')') IREP
      IREP=0
      GOTO 1001
C
  804 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECRBIN numero'',I6,
     S           '' *****'')') IREP
      IREP=0
      GOTO 1001
C**
C     9.  - CI-DESSOUS, ETIQUETTES DE BRANCHEMENT SI ERREUR DIMENSIONS.
C-----------------------------------------------------------------------
C
  901 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT=
     S       '(''***** Longueur d''''article d''''entete de ='',
     S         I6,'' non gerable *****'')') ILONGA
      IREP=0
      GOTO 1001
C
  902 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT=
     S       '(''***** Longueur d''''article de donnees='',
     S         I6,'' non gerable *****'')') ILONGA
      IREP=0
      GOTO 1001
C
#ifndef ieee
  907 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''*** Erreur '',A,I8,
     S       '' article "'',A,''," lgr.convers='',I8,'' ***'')')
     S            CLFOCV,IREPON,CLNOMA,ILONCV
      IREP=0
      GOTO 1001
C
#endif
  911 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT=
     S       '(''***** Article d''''entete "'',A,''", long='',
     S         I6,'' non conforme FA *****'')') CLNOMA, ILONGA
      IREP=0
      GOTO 1001
C**
C    10.  -  MESSAGERIE AVEC "ABORT".
C-----------------------------------------------------------------------
C
 1001 CONTINUE
C
      INIMES=1
      LLFATA=.TRUE.
      CLNSPR='impofa'
      CALL LFIEMS (INUMEE,INIMES,IREP,LLFATA,CLMESS,CLNSPR,CLACTI)
C
 9001 FORMAT (/)
C
 9010 FORMAT (TR1,78('X'))
C
 9020 FORMAT (TR1,'X',T79,'X')
C
 9030 FORMAT (TR1,'X',TR10,
     S        'ATTENTION: on ecrase les dates (d)ecrites ci-dessus ',
     S        T79,'X',/,TR1,'X',TR21,
     S        'par celles du fichier d''origine...',T79,'X')
C
 9040 FORMAT (TR1,'X',TR2,'Date_Heure de ',A,':',T60,'a',I9.6,'_',
     S        I6.6,T79,'X')
C
 9050 FORMAT (TR1,'X',TR10,
     S        'ATTENTION: correction automatique par mise a 1 du ',
     S        'type de 'T79,'X',/,TR1,'X',TR21,
     S        'representation de champ pour ',I4,
     S        ' champs spectraux',T79,'X')
C
      END
