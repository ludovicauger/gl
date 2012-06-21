      SUBROUTINE FANOUV ( KREP, KNUMER, LDNOMM, CDNOMF, CDSTTU, LDERFA,
     S                    LDIMST, KNIMES, KNBARP, KNBARI, CDNOMC )
#include "facom0.h"
C****
C        Sous-programme d'OUVERTURE d'une unite logique "Fichier ARPEGE"
C     Il s'agit d'un fichier indexe, traite par le logiciel LFI.
C
C      FANOUV est derive de FAITOU, mais ne fait pas l'appel a la couche LFI
C             pour l'ouverture reelle.
C
C      utilise par : OPENFA, ....
C                    pour la seule compression des donnees par des processeurs
C                    qui ne font pas d'ecriture effective sur disque
C
      CHARACTER CPNOMD*(*)
      PARAMETER ( CPNOMD='%%%%% FICHIER SANS NOM %%%%%' )
C
C**
C     ARGUMENTS : Ce sont les memes que pour "LFIOUV", avec CDNOMC comme
C                 argument supplementaire.
C
C                 KREP   (Sortie) ==> Code-reponse du sous-programme;
C                 KNUMER (Entree) ==> Numero de l'unite logique;
C                 LDNOMM (Entree) ==> Vrai si l'unite logique doit etre
C                                     associee a un NOM de Fichier EXP-
C                                     LICITE lors de l'"OPEN" FORTRAN;
C                 CDNOMF (Entree) ==> Nom de fichier explicite, si
C                                     *LDNOMM* est VRAI - Meme si ce
C                                     n'est pas le cas, ce *DOIT* ETRE
C                                     UN OBJET DE TYPE "CHARACTER" .
C                 CDSTTU (Entree) ==> "STATUS" pour l'"OPEN" FORTRAN
C                                     ('OLD','NEW','UNKNOWN','SCRATCH')
C                                     par defaut, mettre 'UNKNOWN';
C                 LDERFA (Entree) ==> Option d'erreur fatale;
C                 LDIMST (Entree) ==> Option impression de Statistiques
C                                     au moment de la fermeture;
C                 KNIMES (Entree) ==> Niveau de la Messagerie (0,1 ou 2)
C                                     ( 0==>Rien, 2==>Tout )
C                 KNBARP (Entree) ==> Nombre d'articles logiques prevus,
C                                     ce qui n'est utilise que lors de
C                                     la Creation du fichier,
C                                     et qui n'empeche quand meme pas
C                                     d'avoir plus d'articles logiques;
C                 KNBARI (Sortie) ==> Nombre d'articles logiques de don-
C                                     nees sur le fichier, initialement.
C                                     (zero si creation)
C                 CDNOMC (Entree) ==> Nom du CADRE associe au fichier.
C*
C     N.B. :  Pour un fichier en mode creation, ce cadre doit avoir ete
C          defini au prealable (via le sous-programme FACADE, ou par
C          l'ouverture d'un fichier preexistant).
C             Pour un fichier ARPEGE preexistant, le cadre est lu sur le
C          fichier; s'il etait deja defini auparavant, il y a controle
C          de coherence entre les deux versions du cadre.
C
#include "precision.h"
C
#include "facomp.h"
#include "facom1.h"
C
      INTEGER KREP, KNUMER, KNIMES, KNBARP, KNBARI
C
      INTEGER IRANG, INUMER, IRANMS, IREPOU, ILNOMC, ILOMIN, IREP, J
      INTEGER INBARP, IRANER, IRANGC, INPAHE, INLATI, ISULEI, INPIND
      INTEGER INPGEO, INIVER, ILONGA, ITRONC, ILACTI, INIMES, INXLON
      INTEGER ITYPTR, IPHASE, IGARDE, IPOSEX, IPUILA
C
      INTEGER IDIMEN (JPCADI), IRDPOL (JPXPAH+JPXIND)
      INTEGER IDATEF (JPLDAT)
      INTEGER (KIND=JPDBLE) ILDIMEN(JPCADI),ILRDPOL(JPXPAH+JPXIND)
      INTEGER (KIND=JPDBLE) ILPNVER, ILDATEF(JPLDAT)
C
      REAL (KIND=JPDBLR) ZCHMID (JPCAFS), ZSINLA (JPXGEO)
      REAL (KIND=JPDBLR) ZHYBRI (0:(1+JPXNIV)*2)
C
      LOGICAL LDNOMM, LDERFA, LDIMST, LLVERG, LLNOUF, LLNOUC, LLRLFI
      LOGICAL LLMODC, LLREDF, LLMODA, LLMLAM
C
      CHARACTER CDNOMF*(*), CDSTTU*(*), CDNOMC*(*)
C
#include "facom2.h"
C**
C     1.  -  CONTROLES DIVERS, ET OUVERTURE DU FICHIER AU SENS "LFI".
C-----------------------------------------------------------------------
C
C     Controle sommaire sur les arguments...le reste est "sous-traite"
C     au sous-programme LFIOUV.
C
      IRANG=0
      IRANER=0
      IRANMS=0
      IREPOU=JPNIIL
      LLRLFI=.FALSE.
      LLVERG=.FALSE.
      ILNOMC=LEN (CDNOMC)
      ILOMIN=MIN ( LEN (CDNOMF), LEN (CDSTTU), ILNOMC)
C
C        L'appel ci-dessous est legerement anticipe, de maniere a
C     initialiser les variables globales du logiciel s'il s'agit
C     du premier appel a un sous-programme de ce logiciel.
C
      CALL FANUMU (KNUMER,IRANG)
C
      IF (ILOMIN.LE.0) THEN
        IREP=-65
        GOTO 1001
      ELSEIF (IRANG.NE.0) THEN
C
C            Controle de non-ouverture prealable (au sens du logiciel)
C
        IREP=-55
        IRANMS=IRANG
        GOTO 1001
      ENDIF
C
C             Verrouillage global, si necessaire.
C
      IF (LFAMUL) CALL LFIVER (VRGLAS,'ON')
      LLVERG=LFAMUL
C
C        A-t-on deja atteint le nombre limite de fichiers ARPEGE
C     ouverts simultanement ? Si non, on cherche un emplacement libre
C     dans la table NULOGI (logiquement, il devrait en exister un)
C
      IF (NFIOUV.GE.JPNXFA) THEN
        IREP=-56
        GOTO 1001
      ELSE
C
        DO 101 J=1,JPNXFA
C
        IF (NULOGI(J).EQ.JPNIIL) THEN
          IRANG=J
          GOTO 102
        ENDIF
C
  101   CONTINUE
C
        IREP=-66
        GOTO 1001
C
  102   CONTINUE
C
      ENDIF
C
C              Ouverture du fichier au sens du logiciel LFI.
C     (on ajoute au nombre d'articles prevus par l'utilisateur les
C      articles constituant le cadre, la date et l'identificateur)
C
!     INBARP=KNBARP+7
!     CALL LFIOUV (IREPOU,KNUMER,LDNOMM,CDNOMF,CDSTTU,LDERFA,LDIMST,
!    S             KNIMES,INBARP,KNBARI)
C
!     IF (IREPOU.NE.0.AND.IREPOU.NE.-11) THEN
!       IREP=IREPOU
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ENDIF
C**
C     2.  -  CONTROLES SPECIFIQUES AU LOGICIEL DE FICHIERS ARPEGE.
C-----------------------------------------------------------------------
C
      LLNOUF=KNBARI.EQ.0
      CALL FANUCA (CDNOMC,IRANGC,.FALSE.)
      LLNOUC=IRANGC.EQ.0
C
      IF (LLNOUF) THEN
C
        IF (LLNOUC) THEN
          IREP=-57
          GOTO 1001
        ELSE
C
C         Fichier en mode creation et cadre predefini... OK a ce niveau.
C
C       On ecrit les articles definissant le cadre sur le fichier,
C     ainsi qu'un article ayant pour nom l'identificateur "par defaut",
C     (en fait, le nom du cadre) de maniere a ce que cet article soit
C     sequentiellement celui qui suit le dernier article du cadre.
C
          LLMLAM=LIMLAM(IRANGC)
C          
          IDIMEN(1)=MTRONC(IRANGC)
          INLATI=NLATIT(IRANGC)
          IF (.NOT.LLMLAM) THEN
             INPAHE=(1+INLATI)/2
          ELSE
             INPAHE=8
             ISULEI=NOZPAR(1,IRANGC)
C
             INPIND=2*ISULEI+4
             INPGEO=18
          ENDIF                   
          IDIMEN(2)=INLATI
          IDIMEN(3)=NXLOPA(IRANGC)
          INIVER=NNIVER(IRANGC)
          IDIMEN(4)=INIVER
          IDIMEN(5)=NTYPTR(IRANGC)
          ZCHMID(1)=SSLAPO(IRANGC)
          ZCHMID(2)=SCLOPO(IRANGC)
          ZCHMID(3)=SSLOPO(IRANGC)
          ZCHMID(4)=SCODIL(IRANGC)
          ZHYBRI(0)=SPREFE(IRANGC)
          ILNOMC=NLCCAD(IRANGC)
          CLNOMA=CDNOMC
C
          IF (.NOT.LLMLAM) THEN
C
             DO 201 J=1,INPAHE
             IRDPOL(J)=NLOPAR(J,IRANGC)
             IRDPOL(INPAHE+J)=NOZPAR(J,IRANGC)
             ZSINLA(J)=SINLAT(J,IRANGC)
  201        CONTINUE
C
          ELSE
             DO 211 J=1,INPGEO
                ZSINLA(J)=SINLAT(J,IRANGC)
  211        CONTINUE
             DO 213 J=1,INPAHE
                IRDPOL(J)=NLOPAR(J,IRANGC)
  213        CONTINUE
             DO 215 J=1,INPIND
                IRDPOL(INPAHE+J)=NOZPAR(J,IRANGC)
  215        CONTINUE
C
          ENDIF
C
          DO 202 J=0,INIVER
          ZHYBRI(J+1)=SFOHYB(1,J,IRANGC)
          ZHYBRI(J+2+INIVER)=SFOHYB(2,J,IRANGC)
  202     CONTINUE
C
!         LLRLFI=.TRUE.
!         ILDIMEN=IDIMEN
!         CALL LFIECR (IREP,KNUMER,CPCADI,ILDIMEN,JPCADI)
!         IDIMEN=ILDIMEN
!         IF (IREP.NE.0) GOTO 1001
C
!         CALL LFIECR (IREP,KNUMER,CPCAFS,ZCHMID,JPCAFS)
!         IF (IREP.NE.0) GOTO 1001
C
!        IF (.NOT.LLMLAM) THEN
C
!            ILONGA=INPAHE*2
!            ILRDPOL=IRDPOL
!            CALL LFIECR (IREP,KNUMER,CPCARP,ILRDPOL,ILONGA)
!            IRDPOL=ILRDPOL
!            IF (IREP.NE.0) GOTO 1001
C
!            ILONGA=INPAHE
!            CALL LFIECR (IREP,KNUMER,CPCASL,ZSINLA,ILONGA)
!            IF (IREP.NE.0) GOTO 1001
C
!         ELSE
C
!            ILONGA=INPAHE+INPIND
!            ILRDPOL=IRDPOL
!            CALL LFIECR (IREP,KNUMER,CPCARP,ILRDPOL,ILONGA)
!            IRDPOL=ILRDPOL
!            IF (IREP.NE.0) GOTO 1001
C
!            ILONGA=INPGEO
!            CALL LFIECR (IREP,KNUMER,CPCASL,ZSINLA,ILONGA)
!            IF (IREP.NE.0) GOTO 1001
C
!         ENDIF
C           
!         ILONGA=1+(1+INIVER)*2
!         CALL LFIECR (IREP,KNUMER,CPCACH,ZHYBRI,ILONGA)
!         IF (IREP.NE.0) GOTO 1001
C
!         ILPNVER=JPNVER
!         CALL LFIECR (IREP,KNUMER,CLNOMA(1:ILNOMC),ILPNVER,1)
!         IF (IREP.NE.0) GOTO 1001
C
!         LLRLFI=.FALSE.
!         GOTO 300
        ENDIF
C
      ENDIF
C*
C     2.1 - Fichier preexistant...lecture et controle du Cadre "Fichier"
C-----------------------------------------------------------------------
C
!     CALL LFINFO (IREP,KNUMER,CPCADI,ILONGA,IPOSEX)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ELSEIF (ILONGA.EQ.0) THEN
!       IREP=-60
!       GOTO 1001
!     ELSEIF (ILONGA.NE.JPCADI) THEN
!       IREP=-61
!       GOTO 1001
!     ENDIF
C
!     ILDIMEN=IDIMEN
!     CALL LFILEC (IREP,KNUMER,CPCADI,ILDIMEN,JPCADI)
!     IDIMEN=ILDIMEN
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ENDIF
C
!     CALL LFINFO (IREP,KNUMER,CPCAFS,ILONGA,IPOSEX)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ELSEIF (ILONGA.EQ.0) THEN
!       IREP=-60
!       GOTO 1001
!     ELSEIF (ILONGA.NE.JPCAFS) THEN
!       IREP=-61
!       GOTO 1001
!     ENDIF
C
!     CALL LFILEC (IREP,KNUMER,CPCAFS,ZCHMID,JPCAFS)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ENDIF
C
C        Coherence des dimensions par rapport aux valeurs "licites",
C     que l'on doit faire avant de poursuivre les lectures.
C
!     IF(IDIMEN(5).LT.0) LLMLAM = .TRUE.
!     ITRONC=IDIMEN(1)
!     INLATI=IDIMEN(2)
!     INPAHE=(1+INLATI)/2
!     INXLON=IDIMEN(3)
!     INIVER=IDIMEN(4)
!     ITYPTR=IDIMEN(5)
!     IPHASE=1
!     IGARDE=1
!     CALL FACADI (IREP,CDNOMC,ITYPTR,ZCHMID(1),ZCHMID(2),ZCHMID(3),
!    S             ZCHMID(4),ITRONC,INLATI,INXLON,IRDPOL(1),
!    S             IRDPOL(JPXPAH+1),ZSINLA,
!    S             INIVER,ZHYBRI(0),ZHYBRI(1),ZHYBRI(JPXNIV+2),
!    S             LLMODC,LLREDF,IPHASE,IRANGC,ILNOMC,IGARDE)
!     IF (IREP.NE.0) GOTO 1001
C
!     CALL LFINFO (IREP,KNUMER,CPCARP,ILONGA,IPOSEX)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ELSEIF (ILONGA.EQ.0) THEN
!       IREP=-60
!       GOTO 1001
!     ELSEIF (ILONGA.NE.INPAHE*2) THEN
!       IF (.NOT.LLMLAM) THEN
!          IREP=-61
!          GOTO 1001
!       ENDIF    
!     ENDIF
C
!     ILRDPOL=IRDPOL
!     CALL LFILEC (IREP,KNUMER,CPCARP,ILRDPOL,ILONGA)
!     IRDPOL=ILRDPOL
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ENDIF
C
!     CALL LFINFO (IREP,KNUMER,CPCASL,ILONGA,IPOSEX)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ELSEIF (ILONGA.EQ.0) THEN
!       IREP=-60
!       GOTO 1001
!     ELSEIF (ILONGA.NE.INPAHE) THEN
!       IF (.NOT.LLMLAM) THEN
!          IREP=-61
!          GOTO 1001
!       ENDIF      
!     ENDIF
C
!     CALL LFILEC (IREP,KNUMER,CPCASL,ZSINLA,ILONGA)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ENDIF
C
!     CALL LFINFO (IREP,KNUMER,CPCACH,ILONGA,IPOSEX)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ELSEIF (ILONGA.EQ.0) THEN
!       IREP=-60
!       GOTO 1001
!     ELSEIF (ILONGA.NE.1+(1+INIVER)*2) THEN
!       IF (.NOT.LLMLAM) THEN
!          IREP=-61
!          GOTO 1001
!       ENDIF      
!     ENDIF
C
!     CALL LFILEC (IREP,KNUMER,CPCACH,ZHYBRI,ILONGA)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ENDIF
C
C        Tests complementaires sur les valeurs lues.
C
!     IPHASE=2
!     CALL FACADI (IREP,CDNOMC,ITYPTR,ZCHMID(1),ZCHMID(2),ZCHMID(3),
!    S             ZCHMID(4),ITRONC,INLATI,INXLON,IRDPOL(1),
!    S             IRDPOL(INPAHE+1),ZSINLA,
!    S             INIVER,ZHYBRI(0),ZHYBRI(1),ZHYBRI(INIVER+2),
!    S             LLMODC,LLREDF,IPHASE,IRANGC,ILNOMC,IGARDE)
!     IF (IREP.NE.0) GOTO 1001
C*
C     2.2 - Fichier preexistant...l'identificateur du fichier est le
C           premier article suivant les articles du cadre.
C-----------------------------------------------------------------------
C
!     CALL LFICAS (IREP,KNUMER,CLNOMA,ILONGA,IPOSEX,.FALSE.)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ELSEIF (ILONGA.EQ.0) THEN
!       IREP=-110
!       GOTO 1001
!     ENDIF
C
C*
C     2.3 - Fichier preexistant...lecture et controle de l'article DATE.
C-----------------------------------------------------------------------
C
!     CALL LFINFO (IREP,KNUMER,CPDATE,ILONGA,IPOSEX)
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ELSEIF (ILONGA.EQ.0) THEN
!       IREP=-62
!       GOTO 1001
!     ELSEIF (ILONGA.NE.JPLDAT) THEN
!       IREP=-63
!       GOTO 1001
!     ENDIF
C
!     ILDATEF=IDATEF
!     CALL LFILEC (IREP,KNUMER,CPDATE,ILDATEF,JPLDAT)
!     IDATEF=ILDATEF
C
!     IF (IREP.NE.0) THEN
!       LLRLFI=.TRUE.
!       GOTO 1001
!     ENDIF
C
C        La ligne ci-dessous oblige FANDAI  a stocker la date dans MADATE
C
      LCREAF(IRANG)=.FALSE.
C
C        Controle de la Date fichier, et stockage dans MADATE.
C
!  IDATEF arbitraire pour contenter FACOND
      IDATEF(1) = 1993
      IDATEF(2) = 9
      IDATEF(3) = 2
      IDATEF(4) = 0
      IDATEF(5) = 0
      IDATEF(6) = 1
      IDATEF(7) = 0
      IDATEF(8) = 0
      IDATEF(9) = 1
      IDATEF(10) = 0
      IDATEF(11) = 0

      DO J=1,JPLDAT
        MADATE(J,IRANG)=IDATEF(J)
      ENDDO

!     CALL FANDAI (IREP,IRANG,IDATEF,LLMODA)
!     IF (IREP.NE.0) GOTO 1001
C
C         Definition du Cadre proprement dite.
C
!     IPHASE=3
!     CALL FACADI (IREP,CDNOMC,ITYPTR,ZCHMID(1),ZCHMID(2),ZCHMID(3),
!    S             ZCHMID(4),ITRONC,INLATI,INXLON,IRDPOL(1),
!    S             IRDPOL(INPAHE+1),ZSINLA,
!    S             INIVER,ZHYBRI(0),ZHYBRI(1),ZHYBRI(INIVER+2),
!    S             LLMODC,LLREDF,IPHASE,IRANGC,ILNOMC,IGARDE)
!     IF (IREP.NE.0) GOTO 1001
C**
C     3.  -  ON MET A JOUR LES TABLES RELATIVES AUX FICHIERS.
C-----------------------------------------------------------------------
C
  300 CONTINUE
!
      IREPOU=0
!
C
      NFIOUV=NFIOUV+1
      NULIND(NFIOUV)=IRANG
      NULOGI(IRANG)=KNUMER
      NUCADR(IRANG)=IRANGC
C
      LNOMME(IRANG)=LDNOMM
      NIVOMS(IRANG)=KNIMES
      LERRFA(IRANG)=LDERFA
      LCREAF(IRANG)=LLNOUF
      NBFPDG(IRANG)=NBIPDG
      NBFCSP(IRANG)=NBICSP
      NPUFLA(IRANG)=NPUILA
      NMFDPL(IRANG)=NMIDPL
      NFGRIB(IRANG)=NIGRIB
      CIDENT(IRANG)=CLNOMA
      ITRONC=MTRONC(IRANGC)
      NSTROF(IRANG)=MIN (NSTROI,ITRONC-1)
      IRANER=IRANG
      IRANMS=IRANG
C
C Appel a FAINOC pour interpreter les eventuels defauts
C de -1 pris par NBFPDG, NBFCSP, NSTROF et NPUFLA en
C IRANG-ieme position.
C
      CALL FAINOC ( IRANG )
C
      IRANER=IRANG
      IRANMS=IRANG
      IPUILA=NPUFLA(IRANG)
C
      IF (IPUILA.GT.0) THEN
C
        DO 301 J=1,ITRONC
        FLAP1D(J,IRANG)=XLAP1D(J,0)**IPUILA
  301   CONTINUE
        DO 3010 J=1,JPXTRO*JPXTRO
        FLAP1DA(J,IRANG)=XLAP1DA(J,0)**IPUILA
 3010   CONTINUE        
C
      ELSEIF (IPUILA.LT.0) THEN
C
        DO 302 J=1,ITRONC
        FLAP1D(J,IRANG)=XLAP1D(J,1)**(-IPUILA)
  302   CONTINUE
        DO 3020 J=1,JPXTRO*JPXTRO
        FLAP1DA(J,IRANG)=XLAP1DA(J,1)**(-IPUILA)
 3020   CONTINUE        
C
      ENDIF
C
      IF (LFAMUL) CALL LFIVER (VRFICH(IRANG),'ASGN')
C
C        On incremente le nombre de fichiers attaches au cadre specifie.
C
      NULCAD(IRANGC)=NULCAD(IRANGC)+1
      IREP=IREPOU
      GOTO 1001
C**
C     9.  - CI-DESSOUS, ETIQUETTES DE BRANCHEMENT EN CAS D'ERREUR E/S.
C-----------------------------------------------------------------------
C
  901 CONTINUE
      CLACTI='INQUIRE'
C
C      AU CAS OU, ON FORCE LE CODE-REPONSE ENTREE/SORTIE A ETRE POSITIF.
C
      IREP=IABS (IREP)
C**
C    10.  -  PHASE TERMINALE : MESSAGERIE, AVEC "ABORT" EVENTUEL,
C            VIA LE SOUS-PROGRAMME "LFIEMS" .
C-----------------------------------------------------------------------
C
 1001 CONTINUE
      KREP=IREP
      LLFATA=LLMOER (IREP,IRANER)
C
      IF (LLFATA) THEN
        INIMES=2
      ELSE
        INIMES=IXNVMS (IRANMS)
      ENDIF
C
C           Deverrouillage global eventuel.
C
      IF (LLVERG) CALL LFIVER (VRGLAS,'OFF')
C
      IF (.NOT.LLFATA.AND.INIMES.EQ.0) RETURN
C
      CLNSPR='FANOUV'
C
      IF (INIMES.EQ.2) THEN
C
        IF (ILNOMC.GT.0) THEN
          ILACTI=MIN (LEN (CLACTI),ILNOMC)
          CLACTI(1:ILACTI)=CDNOMC(1:ILNOMC)
        ELSE
          ILACTI=8
          CLACTI=CHAINC(:ILACTI)
        ENDIF
C
        WRITE (UNIT=CLMESS,FMT='(''KREP='',I4,'', KNUMER='',I3,
     S     '', LDNOMM= '',L1,'', CDSTTU='''''',A7,'''''', LDERFA= '',L1,
     S     '',  LDIMST= '',L1,
     S         '', KNIMES='',I2,'', KNBARP='',I6,'' KNBARI='',I6)')
     S   KREP,KNUMER,LDNOMM,CDSTTU,LDERFA,LDIMST,KNIMES,KNBARP,KNBARI
        CALL FAIPAR (KNUMER,INIMES,IREP,.FALSE.,CLMESS,CLNSPR,
     S               CLACTI(1:ILACTI),LLRLFI)
        CLMESS='CDNOMC='''//CLACTI(1:ILACTI)//''''
        CALL FAIPAR (KNUMER,INIMES,IREP,LLFATA,CLMESS,CLNSPR,
     S               CLACTI(1:ILACTI),LLRLFI)
      ENDIF
C
      RETURN
      END
