      PROGRAM EXPOFA
C****
C     Programme *EXPOFA* - Realisation d'une version export d'un
C     "Fichier ARPEGE" (ou ALADIN) pour un systeme avec meme nombre
C     de bits et de caracteres par mot machine, et la meme configu-
C     ration de LFI en termes de longueur d'article elementaire
C     et de nombre maximum de caracteres par nom d'article
C     (memes JPLARD et JPNCPN).
C
C     Ce programme utilise des raccourcis, en attendant de pouvoir
C     disposer d'outils plus generaux au niveau LFI.
C
C     Auteur: Jean Clochard, METEO FRANCE, SCEM/TTI/DAO, Juin 1996.
C
C     Modifications:
C
C     17/07/97, J. Clochard - Possibilite de specifier un facteur
C                             multiplicatif pour le fichier en sortie
C                             diferent de celui du fichier d'entree.
C
C     xx/05/98, J. Clochard - Utilisation des entrees/sorties C enrobees
C                             pour l'acces FORTRAN par les routines PB*.
C                             Interfacage ad hoc pour caracteres.
C
C     20/01/99, D. PARADIS  - Introduction d'un facteur multiplicatif
C                             pour le fichier d'entree.
C
#include "facomp.h"
C
#include "lficom0.h"
#include "precision.h"
C
      INTEGER JPISE0, JPISE1, JPISE2, JPISE3, JPISE4, JPRSE2, JPRSE3
      INTEGER JPLENP, JPXHYB, JPDFOU, JPXRDP, JPXYZ1, JPXYZ2, JPXVLC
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
      PARAMETER ( JPXVLC=2+JPXCHA )
C
#include "lficom1.h"
C
      CHARACTER CLTYPE*10, CLNOME*(JPLFTX), CLSTTO*7, CLOPEM*7, CLACOP*1
      CHARACTER CLNOMS*(JPLFTX), CLSTTF*6, CLOPER*1
      CHARACTER*(JPNCPN) CLNOMC, CLNOMA
C
      INTEGER (KIND=JPDBLE) IFOURT (JPDFOU), IVALCO (JPXVLC)
C
      INTEGER IOPTIO, IREP, INUMEE, INUMES, INIMES, IFACTM, IFACTE
      INTEGER IREPON, INBARP, INBART, INALDO, ILOTOT, IPOSFI
      INTEGER ILONGA, IPOSEX, ITYPCO
      INTEGER IDATEF (JPLDAT), INATUR, ILDESC, ILUTEC, IAUXIL, INBIMO
      INTEGER ILNONC, ILGRIB, ISEC0 (JPISE0), ISEC1 (JPISE1)
      INTEGER ISEC2 (JPISE2), ISEC3 (JPISE3), ISEC4(JPISE4), IWORD
C
      LOGICAL LLNOMM, LLERFA, LLIMST, LLAVAN, LLBLOC, LLCOSP
C
      REAL ZFOURT (JPDFOU), ZVALCO (JPXVLC)
      REAL ZSEC2 (JPRSE2), ZSEC3 (JPRSE3), ZSEC4 (JPLENP)
C
      EQUIVALENCE ( IVALCO, ZVALCO )
C**
C     1.  -  INITIALISATIONS ET CONTROLES.
C-----------------------------------------------------------------------
C
      READ (UNIT=*,FMT=*) CLTYPE, CLNOME, CLNOMS, INIMES, IFACTM, IFACTE
C
      INBIMO=JPNBIM
      LLBLOC=.FALSE.
      INUMEE=1
      INBARP=1
      LLNOMM=.TRUE.
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      CLSTTO='OLD'
      CLSTTF='KEEP'
      LLAVAN=.TRUE.
      CLNOMC='export'//CLTYPE
C
      CLOPER='L'
      CLACOP='w'
C
      IAUXIL=INDEX (CLTYPE,'_dp')
C
      IF (IAUXIL.EQ.0) THEN
        ILUTEC=INDEX (CLTYPE//' ',' ')-1
      ELSE
        ILUTEC=IAUXIL-1
      ENDIF
C
C       Prise en compte du facteur multiplicatif du fichier d'entree
C     "IFACTE" prealablement a l'ouverture de ce fichier.
C
      CALL LFIAFM (IREP, INUMEE, IFACTE)
C
C
C       Ouverture au sens FA plutot que LFI de maniere a verifier la
C     nature du fichier d'entree, et appel a FADIES pour controler en
C     plus l'article date. Ainsi, pas de soucis ulterieurs sur les
C     articles descripteurs.
C
      CALL FAITOU (IREP,INUMEE,LLNOMM,CLNOME,CLSTTO,LLERFA,LLIMST,
     S             INIMES,INBARP,INBART,CLNOMC)
C
      CALL FADIES (IREP,INUMEE,IDATEF)
C
      CLOPEM='PBOPEN'
      CALL PBOPEN (INUMES,CLNOMS,CLACOP,IREPON)
C
      IF (IREPON.NE.0) THEN
        GOTO 821
      ENDIF
C
C              Preparation du debut du fichier export.
C
      CALL EXPDLF (IREP,INUMEE,INUMES,CLTYPE(:ILUTEC),IFACTM,
     S             INALDO,ILOTOT,ILONGA,IPOSFI,LLBLOC)
C
      IF (ILONGA.GT.JPXVLC) THEN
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
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) GOTO 901
      CALL LFILEC (IREP,INUMEE,CLNOMA,IFOURT,ILONGA)
      CALL ECRINT (IREP,INUMES,IFOURT,ILONGA,CLTYPE(:ILUTEC),INBIMO,
     S             LLBLOC)
C
      IF (IREP.NE.0) GOTO 801
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) GOTO 901
      CALL LFILEC (IREP,INUMEE,CLNOMA,ZFOURT,ILONGA)
      CALL ECREAL (IREP,INUMES,ZFOURT,ILONGA,CLTYPE(:ILUTEC),INBIMO,
     S             LLBLOC)
C
      IF (IREP.NE.0) GOTO 803
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) GOTO 901
      CALL LFILEC (IREP,INUMEE,CLNOMA,IFOURT,ILONGA)
      CALL ECRINT (IREP,INUMES,IFOURT,ILONGA,CLTYPE(:ILUTEC),INBIMO,
     S             LLBLOC)
C
      IF (IREP.NE.0) GOTO 801
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) GOTO 901
      CALL LFILEC (IREP,INUMEE,CLNOMA,ZFOURT,ILONGA)
      CALL ECREAL (IREP,INUMES,ZFOURT,ILONGA,CLTYPE(:ILUTEC),INBIMO,
     S             LLBLOC)
C
      IF (IREP.NE.0) GOTO 803
      IPOSFI=IPOSFI+ILONGA
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) GOTO 901
      CALL LFILEC (IREP,INUMEE,CLNOMA,ZFOURT,ILONGA)
      CALL ECREAL (IREP,INUMES,ZFOURT,ILONGA,CLTYPE(:ILUTEC),INBIMO,
     S             LLBLOC)
C
      IF (IREP.NE.0) GOTO 803
      IPOSFI=IPOSFI+ILONGA
C*
C     2.2 -  ARTICLE DONT LE NOM SERT D'IDENTIFIANT.
C-----------------------------------------------------------------------
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) GOTO 901
      IFOURT(1)=ILONGA
      CALL ECRINT (IREP,INUMES,IFOURT,1,CLTYPE(:ILUTEC),INBIMO,
     S             LLBLOC)
C
      IF (IREP.NE.0) GOTO 801
      IPOSFI=IPOSFI+1
C*
C     2.3 -  ARTICLE CONTENANT LA DATE.
C-----------------------------------------------------------------------
C
      CALL LFICAS (IREP,INUMEE,CLNOMA,ILONGA,IPOSEX,LLAVAN)
      IF (ILONGA.LE.0.OR.ILONGA.GT.JPDFOU) GOTO 901
      CALL LFILEC (IREP,INUMEE,CLNOMA,IFOURT,ILONGA)
      CALL ECRINT (IREP,INUMES,IFOURT,ILONGA,CLTYPE(:ILUTEC),INBIMO,
     S             LLBLOC)
C
      IF (IREP.NE.0) GOTO 801
      IPOSFI=IPOSFI+ILONGA
C*
C     2.4 -  AUTRES ARTICLES, SUPPOSES DE LA FORME "CHAMP".
C-----------------------------------------------------------------------
C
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
C           ou on a (0,0) pour des coefficients spectraux sans codage.
C           Mais dans le cas present, ce n'est pas genant.
C
      ITYPCO=IVALCO(1)
      INATUR=IVALCO(2)
C
C     WRITE (UNIT=CLMESS,FMT='('' expofa - IVALCO='',I2,'', INATUR='',
C    S       I2)') ITYPCO, INATUR
C     CALL REMARK2 (CLMESS(2:80))
C
      IF (ITYPCO.LT.0.OR.ITYPCO.GT.2.OR.INATUR.LT.0.OR.INATUR.GT.1.OR.
     S    (ITYPCO.GT.0.AND.INATUR.EQ.1.AND.IVALCO(4).LT.0)) THEN
C
C        Cet article n'est pas de la forme "champ"...
C     on essaie de le traiter -par defaut- en type reel.
C
        CALL ECREAL (IREP,INUMES,ZVALCO,ILONGA,CLTYPE(:ILUTEC),INBIMO,
     S               LLBLOC)
C
        IF (IREP.NE.0) GOTO 803
C
      ELSEIF (ITYPCO.EQ.0) THEN
C
C        Champ non code, en fait: 2 entiers, et le reste en reels.
C
        CALL ECRINT (IREP,INUMES,IVALCO,2,CLTYPE(:ILUTEC),INBIMO,
     S               LLBLOC)
C
        IF (IREP.NE.0) GOTO 801
C
        CALL ECREAL (IREP,INUMES,ZVALCO(3),ILONGA-2,CLTYPE(:ILUTEC),
     S               INBIMO,LLBLOC)
C
        IF (IREP.NE.0) GOTO 803
C
      ELSEIF (ITYPCO.EQ.1) THEN
C
C        Champ code en GRIB standard (cas inhabituel).
C
C        Format: 3/5 entiers (pdg/csp), puis une chaine GRIB (nombre
C                pair d'octets, avec bourrage sur une frontiere de mot)
C
        ILDESC=3+2*INATUR
        CALL ECRINT (IREP,INUMES,IVALCO,ILDESC,CLTYPE(:ILUTEC),INBIMO,
     S               LLBLOC)
C
        IF (IREP.NE.0) GOTO 801
C
        IREP=0
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,ZSEC4,
     S               JPLENP,IVALCO(ILDESC+1),ILONGA-ILDESC,IWORD,
     S               CLOPER,IREP)
C
        ILGRIB=ISEC0(1)*8
        ILGRIB=JPNBIM*(1+(ILGRIB-1)/JPNBIM)
C
        CALL ECRBIN (IREP,INUMES,IVALCO(ILDESC+1),ILGRIB,
     S               CLTYPE(:ILUTEC),INBIMO,LLBLOC)
C
        IF (IREP.NE.0) GOTO 804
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
        CALL ECRINT (IREP,INUMES,IVALCO,ILDESC,CLTYPE(:ILUTEC),INBIMO,
     S               LLBLOC)
C
        IF (IREP.NE.0) GOTO 801
C
        CALL ECREAL (IREP,INUMES,ZVALCO(ILDESC+1),2,
     S               CLTYPE(:ILUTEC),INBIMO,LLBLOC)
C
        IF (IREP.NE.0) THEN
C
          GOTO 803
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
        CALL ECRBIN (IREP,INUMES,IVALCO(ILDESC+1),ILGRIB,
     S               CLTYPE(:ILUTEC),INBIMO,LLBLOC)
C
        IF (IREP.NE.0) THEN
C
          GOTO 804
C
        ELSEIF (LLCOSP) THEN
C
          CALL ECREAL (IREP,INUMES,ZVALCO(ILONGA-ILNONC+1),ILNONC,
     S                 CLTYPE(:ILUTEC),INBIMO,LLBLOC)
C
          IF (IREP.NE.0) GOTO 803
C
        ENDIF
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
C     3.1 -  BOURRAGE EVENTUEL SUR LE FICHIER DE SORTIE.
C-----------------------------------------------------------------------
C
      CALL EXPFLF (IREP,INUMEE,INUMES,CLTYPE(:ILUTEC),IFACTM,IPOSFI,
     S             LLBLOC)
C*
C     3.2 -  FERMETURE DES FICHIERS.
C-----------------------------------------------------------------------
C
      CLOPEM='PBCLOSE'
      CALL PBCLOSE (INUMES,IREPON)
C
      IF (IREPON.NE.0) THEN
        GOTO 821
      ENDIF
C
      CALL FAIRME (IREP,INUMEE,CLSTTF)
C
      STOP
C**
C     8.  - CI-DESSOUS, ETIQUETTES DE BRANCHEMENT SI ERREUR ECR*/PB*.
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
C
  821 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur '',A,'' numero'',I8,
     S           '' *****'')') CLOPEM, IREP
      IREP=0
      GOTO 1001
C**
C     9.  - CI-DESSOUS, ETIQUETTES DE BRANCHEMENT SI ERREUR DIMENSIONS.
C-----------------------------------------------------------------------
C
  901 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT=
     S       '(''***** Longueur d''''article d''''entete='',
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
C**
C    10.  -  MESSAGERIE AVEC "ABORT".
C-----------------------------------------------------------------------
C
 1001 CONTINUE
C
      INIMES=1
      LLFATA=.TRUE.
      CLNSPR='expofa'
      CALL LFIEMS (INUMEE,INIMES,IREP,LLFATA,CLMESS,CLNSPR,CLACTI)
C
      END
