      SUBROUTINE EXPFLF ( KREP, KNUMER, KNUMES, CDTYPE, KFACTM,
     S                    KPOSFI, LDBLOC )
C****
C     Sous-programme *EXPFLF* - EXPort de la Fin d'un fichier LFI.
C
C     Participe a la ralisation d'une version export d'un
C     fichier LFI a destination d'un systeme avec meme nombre
C     de bits et de caracteres par mot machine, et la meme configu-
C     ration de LFI en termes de longueur d'article elementaire
C     et de nombre maximum de caracteres par nom d'article
C     (memes JPLARD et JPNCPN).
C
C     Ce sous-programme utilise des raccourcis, en attendant de pouvoir
C     disposer d'outils plus generaux au niveau LFI.
C
C     ARGUMENTS D'APPEL:
C
C     KREP   (Sortie) ==> Code-reponse du S/P (0 si OK);
C     KNUMER (Entree) ==> Unite logique LFI a exporter, ouverte
C                         au prealable;
C     KNUMES (Entree) ==> Unite logique resultat de l'export, ouverte
C                         au prealable, et positionnee en debut de
C                         fichier;
C     CDTYPE (Entree) ==> TYPE de systeme distant;
C     KFACTM (Entree) ==> Si #0, FACTeur Multiplicatif a imposer au
C                         fichier en sortie, en lieu et place de celui
C                         du fichier d'entree;
C     KPOSFI (Entree  ==> Position (nombre de mots ecrits) de l'unite
C            +Sortie)     logique KNUMES;
C     LDBLOC (Entree) ==> Vrai si le fichier comporte un BLOCage
C                         (pris en charge par les entrees/sorties
C                          FORTRAN).
C
C     Auteur: Jean Clochard, METEO FRANCE, SCEM/TTI/DAO, Juin 1996.
C
C     Modifications:
C
C     17/07/97, J. Clochard - Possibilite de specifier un facteur
C                             multiplicatif pour le fichier en sortie
C                             diferent de celui du fichier d'entree.
C
#include "lficom0.h"
#include "precision.h"
#include "lficom1.h"
C
      CHARACTER CDTYPE*(*)
C
      INTEGER (KIND=JPDBLE) IFOURT (JPLARX)
C
      INTEGER KREP, KNUMER, KNUMES, ILARPH, INARPH, KPOSFI, KFACTM
      INTEGER IRANG, J, IRESTE, INBIMO, ILOTOT, INALPP, INBALO, INTPPI
      INTEGER INTROU, INALDO, INIMES
C
      LOGICAL LDBLOC
C
#include "lficom2.h"
C**
C     1.  -  INITIALISATIONS ET CONTROLES.
C-----------------------------------------------------------------------
C
      INBIMO=JPNBIM
      CALL LFINUM (KNUMER,IRANG)
      INBALO=MDES1D(IXM(JPNALO,IRANG))
      INTROU=MDES1D(IXM(JPNTRU,IRANG))
      INALDO=INBALO-INTROU
      ILARPH=JPLARD*KFACTM
      INALPP=JPNAPP*KFACTM
      ILOTOT=MDES1D(IXM(JPLTAL,IRANG))
      INTPPI=1+(INALDO-1)/INALPP
      INARPH=1+2*INTPPI+1+(ILOTOT-1)/ILARPH
C**
C     2.  - BOURRAGE EVENTUEL SUR LE FICHIER DE SORTIE.
C-----------------------------------------------------------------------
C
      IF (MOD (KPOSFI,ILARPH).NE.0) THEN
C
        IRESTE=INARPH*ILARPH-KPOSFI
C
        DO 311 J=1,IRESTE
        IFOURT(J)=0
  311   CONTINUE
C
        CALL ECRINT (KREP,KNUMES,IFOURT,IRESTE,CDTYPE,INBIMO,LDBLOC)
C
        IF (KREP.NE.0) GOTO 801
C
      ENDIF
C
      KREP=0
C
      RETURN
C**
C     8.  - CI-DESSOUS, ETIQUETTES DE BRANCHEMENT SI ERREUR ECRINT/CHA.
C-----------------------------------------------------------------------
C
  801 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECRINT numero'',I6,
     S           '' *****'')') KREP
      KREP=0
C**
C    10.  -  MESSAGERIE AVEC "ABORT".
C-----------------------------------------------------------------------
C
 1001 CONTINUE
C
      INIMES=1
      LLFATA=.TRUE.
      CLNSPR='expflf'
      CALL LFIEMS (KNUMER,INIMES,KREP,LLFATA,CLMESS,CLNSPR,CLACTI)
C
      END
