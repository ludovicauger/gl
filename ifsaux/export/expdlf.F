      SUBROUTINE EXPDLF ( KREP, KNUMER, KNUMES, CDTYPE, KFACTM,
     S                    KNALDO, KLTODO, KLONGX, KPOSFI, LDBLOC )
C****
C     Sous-programme *EXPDLF* - EXPort du Debut d'un fichier LFI.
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
C     KFACTM (Entree  ==> Si #0, FACTeur Multiplicatif a imposer au
C            +Sortie)      fichier en sortie, en lieu et place de celui
C                         du fichier d'entree;
C                         Si =0 en entree, vaut en retour le facteur
C                         multiplicatif du fichier d'entree, qui est
C                         conserve pour le fichier de sortie;
C     KNALDO (Sortie) ==> Nombre d'Articles Logiques de DOnnees;
C     KLTODO (Sortie) ==> Longueur TOtale des DOnnees (en mots);
C     KLONGX (Sortie) ==> LONGueur maXimale d'un article de donnees;
C     KPOSFI (Sortie) ==> POSition (nombre de mots ecrits) du FIchier
C                         associe a l'unite logique KNUMES;
C     LDBLOC (Entree) ==> Vrai si le fichier comporte un BLOCage
C                         (pris en charge par les entrees/sorties
C                          FORTRAN).
C
C     Auteur: Jean Clochard, METEO FRANCE, SCEM/TTI/DAO, Juin 1996.
C
C     Modifications:
C
C     09/01/97, J. Clochard - Prise en compte correcte des positions
C                             des articles dans le fichier exporte.
C
C     17/07/97, J. Clochard - Possibilite de specifier un facteur
C                             multiplicatif pour le fichier en sortie
C                             diferent de celui du fichier d'entree.
C
C     xx/05/98, J. Clochard - Interfacage ad hoc pour caracteres.
C
#include "lficom0.h"
#include "precision.h"
#include "lficom1.h"
C
      CHARACTER*(JPNCPN) CLPAGE (JPNXNA*JPFACX) , CLNOMA
      CHARACTER CDTYPE*(*)
C
      INTEGER (KIND=JPDBLE) IFOURT (JPLARX)
C
      INTEGER KREP, KNUMER, KNUMES, ILARPH, INARPH, KPOSFI, KNALDO
      INTEGER IRANG, J, INBALO, INTROU, KLTODO, INTPPI, IFACTM
      INTEGER INXNAR, INBIMO, IALDOR, INALPP, INALPI, JJPPI, JALDO
      INTEGER ILONGA, IPOSEX, INIMES, KLONGX, IPOSEC, KFACTM
C
      LOGICAL LDBLOC, LLAVAN
C
#include "lficom2.h"
C**
C     1.  -  INITIALISATIONS ET CONTROLES.
C-----------------------------------------------------------------------
C
      INBIMO=JPNBIM
      LLAVAN=.TRUE.
      KLONGX=0
      CALL LFINUM (KNUMER,IRANG)
C**
C     2.  -  TRAITEMENT DU PREMIER ARTICLE.
C-----------------------------------------------------------------------
C*
C     2.1 -  RECOPIE DE LA PARTIE STRICTEMENT DOCUMENTAIRE.
C-----------------------------------------------------------------------
C
      DO 211 J=1,JPLDOC
      IFOURT(J)=MDES1D(IXM(J,IRANG))
  211 CONTINUE
C
      DO 212 J=JPLDOC+1,JPLARX
      IFOURT(J)=0
  212 CONTINUE
C*
C     2.2 -  MISE A PLAT: PAS DE TROUS (NI DE DONNEES, NI D'INDEX),
C            PAS DE PAGES DE DONNEES EXCEDENTAIRES OU INUTILES.
C-----------------------------------------------------------------------
C
      INBALO=MDES1D(IXM(JPNALO,IRANG))
      INTROU=MDES1D(IXM(JPNTRU,IRANG))
      KNALDO=INBALO-INTROU
      IFOURT(JPNALO)=KNALDO
      IFOURT(JPNTRU)=0
      ILARPH=MDES1D(IXM(JPLPAR,IRANG))
      IFACTM=ILARPH/JPLARD
      INALPP=MDES1D(IXM(JPXAPI,IRANG))
C
      IF (KFACTM.EQ.0) THEN
C
C       On renvoie dans KFACTM le facteur multiplicatif du fichier
C       d'entree, pour bon usage ulterieur dans EXPFLF.
C
        KFACTM=IFACTM
C
      ELSE
C
C       On change le facteur multiplicatif par rapport a celui du
C       fichier d'entree.
C
        ILARPH=JPLARD*KFACTM
        INALPP=JPNAPP*KFACTM
        IFACTM=KFACTM
      ENDIF
C
      KLTODO=MDES1D(IXM(JPLTAL,IRANG))
      INTPPI=1+(KNALDO-1)/INALPP
      INARPH=1+2*INTPPI+1+(KLTODO-1)/ILARPH
      IFOURT(JPLPAR)=ILARPH
      IFOURT(JPXAPI)=INALPP
      IFOURT(JPNAPH)=INARPH
      IFOURT(JPAXPD)=INARPH
      IFOURT(JPNPIR)=INTPPI
      INXNAR=IFACTM*JPNXNA
C*
C     2.3 -  ECRITURE DU PREMIER ARTICLE.
C-----------------------------------------------------------------------
C
      CALL ECRINT (KREP,KNUMES,IFOURT,ILARPH,CDTYPE,INBIMO,LDBLOC)
C
      IF (KREP.NE.0) GOTO 801
C
      KPOSFI=ILARPH
      print *,'KPOSFI apres article documentaire = ',KPOSFI
C**
C     3.  -  TRAITEMENT DES ARTICLES D'INDEX (BOUCLE SUR LES PAIRES).
C-----------------------------------------------------------------------
C

      IALDOR=0
      IPOSEC=1+(1+2*INTPPI)*ILARPH
      CALL LFIPOS (KREP,KNUMER)
      print *,'INTPPI = ',INTPPI,', INALPP = ',INALPP,
     S        ', KNALDO = ',KNALDO,', INXNAR = ',INXNAR
C
      DO 390 JJPPI=1,INTPPI
C
      INALPI=MIN0 (INALPP,KNALDO-(JJPPI-1)*INALPP)
      print *,'JJPPI = ',JJPPI,', INALPI = ',INALPI
C*
C     3.1 -  TRAITEMENT D'UNE PAIRE D'ARTICLES "SANS TROUS".
C-----------------------------------------------------------------------
C
      DO 311 JALDO=1,INALPI
C
      CALL LFICAS (KREP,KNUMER,CLNOMA,ILONGA,IPOSEX,LLAVAN)
C
      IF (ILONGA.EQ.0) THEN
        KREP=-16
        GOTO 1001
      ENDIF
C
      CLPAGE(JALDO)=CLNOMA
      IFOURT(2*JALDO-1)=ILONGA
      IFOURT(2*JALDO  )=IPOSEC
      IPOSEC=IPOSEC+ILONGA
      KLONGX=MAX (KLONGX,ILONGA)
C
  311 CONTINUE
C*
C     3.2 -  BOURRAGE EVENTUEL DES PAGES D'INDEX.
C-----------------------------------------------------------------------
C
      DO 321 J=INALPI+1,INXNAR
      CLPAGE(J)='**FIN D''INDEX**'
  321 CONTINUE
C
      DO 322 J=2*INALPI+1,ILARPH
      IFOURT(J)=0
  322 CONTINUE
C*
C     3.3 -  ECRITURE DE LA PAIRE D'ARTICLES D'INDEX COURANTE.
C-----------------------------------------------------------------------
C
      CALL ECRCHA (KREP,KNUMES,CLPAGE,INXNAR*JPNCPN,
     S             CDTYPE,INBIMO,LDBLOC)
C
      IF (KREP.NE.0) GOTO 802
      KPOSFI=KPOSFI+ILARPH
C
      CALL ECRINT (KREP,KNUMES,IFOURT,ILARPH,CDTYPE,INBIMO,LDBLOC)
C
      IF (KREP.NE.0) GOTO 801
C
      IALDOR=IALDOR+INALPI
      KPOSFI=KPOSFI+ILARPH
C
  390 CONTINUE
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
      GOTO 1001
C
  802 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECRCHA numero'',I6,
     S           '' *****'')') KREP
      KREP=0
      GOTO 1001
C
  803 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECREAL numero'',I6,
     S           '' *****'')') KREP
      KREP=0
      GOTO 1001
C
  804 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''***** Erreur ECRBIN numero'',I6,
     S           '' *****'')') KREP
      KREP=0
      GOTO 1001
C**
C    10.  -  MESSAGERIE AVEC "ABORT".
C-----------------------------------------------------------------------
C
 1001 CONTINUE
C
      INIMES=1
      LLFATA=.TRUE.
      CLNSPR='expdlf'
      CALL LFIEMS (KNUMER,INIMES,KREP,LLFATA,CLMESS,CLNSPR,CLACTI)
C
      END
