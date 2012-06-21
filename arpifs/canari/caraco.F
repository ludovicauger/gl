      SUBROUTINE CARACO
!--------------------------------------------------------------------
!   CARACO : Rangement des observations d'un meme type par boite
!   ------   et tri des wagons dans un train par ordre de pression
!            decroissante

!  auteur        : Ph. Caille  04/90
!  modifications : Ph. Caille  05/93  passage du FOC au CMAFOC
!                  Ph. Caille  03/96  passage du CMAFOC au CMAFOC
!                  FT          07/98  reperage ancien/nouvel ordre
!                  R. Ajjaji   06/98  Changement de la dimension NMXWAG 
!--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMCT0   , ONLY : LMESSP   ,NPROC
      USE YOMDIMO  , ONLY : NOBTOT   ,NMXWAG   ,NOBTOV   ,NOBNTV
      USE YOMANCS  , ONLY : RMDI
      USE YOMGLOBS , ONLY : NOBTOTP  ,NSTAGLOBS
      USE YOMGLOBS2, ONLY : NSELOBS
      USE YOMMP    , ONLY : MYPROC
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBPNT   ,MAPOMM   ,
     &            MUTILW   ,MPROTP   ,MNBOTP
      USE YOMCMDDR , ONLY : NCD1RM
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMONM   ,NCMOTP   ,
     &            NCMNLV   ,NCMBOX   ,NCMLAT   ,NCMLON   ,NCMSTD
      USE YOMCMBDY , ONLY : NCMESQN  ,NCMPPP
      USE YOMCOCTP , ONLY : NSATEM   ,NRARAD
      USE YOMDIMHA , ONLY : NOBSTOTHA
      USE QARBUR   , ONLY : MORDCA   ,MTYPCA
      USE QABOIT   , ONLY : MPROBO   ,MNBOBO

#ifdef DOC
!  But : Calcul pour chaque observation du numero de la boite
!  ---   geographique qui la contient, puis reagencement du tableau
!        MOBPNT de maniere a ce que l'on puisse acceder par une
!        lecture sequentielle de MOBPNT  aux observations boite par
!        boite. Sont egalement calcules pour chaque boite geographique
!        le numero d'ordre de la premiere observation et le nombre
!        d'observations contenues. Enfin pour chaque observation
!        les parametres observes sont classes par ordre de pression
!        decroissante.
!        Alimentation egalement de 2 tableaux qui permettent en mode
!        "message passing" de reperer les observations par rapport
!        a leur ordre initial (en tenant compte du halo bien sur !).

!  Les differents tris sont faits grace au sous-programme ORDERS.

!  Sequence d'appel     : CALL CARACO
!  ----------------
!  Arguments d'entree   : tout est dans les COMMON
!  ------------------
!  Arguments de sortie  : tout est dans les COMMON
!  -------------------
!  Sous-programme amont : CAMELO
!  --------------------
!  Sous-programmes aval : CABOTU - ORDERS
!  --------------------
!  COMMON utilises      : PARDIMO  YOMDIMO  YOMCT0  YOMANCS
!  ---------------        YOMOBA  YOMCMDDR  YOMCMHDR  YOMCMBDY
!                         YOMCOCTP  YOMMP  YOMDIMHA
!                         QARBUR  QABOIT
!--------------------------------------------------------------------
#endif

#include "fcobs.h"
#include "qabitu.h"

      INTEGER  IOBPNT(NOBTOT),INDEX1(NOBTOT)
      INTEGER(KIND=8)  ISUITE(1,NOBTOT),IWORK(65536)
      INTEGER(KIND=8)  IMAPOMM,IOTP,IVAL,ICOEF
      INTEGER(KIND=8), DIMENSION(:,:), ALLOCATABLE :: IGUANE
      INTEGER, DIMENSION(:), ALLOCATABLE :: INDEX2,IMORCA
      REAL,    DIMENSION(:), ALLOCATABLE :: ZOBS

!--------------------------------------------------------------------
!  - 1 -  Calcul des numeros de boite pour chaque observation
!         ---------------------------------------------------

      DO JO = 1 , NOBTOT
        IADO  = MOBPNT(JO)
        IABOX = 0
        CALL CABOTU (ROBSAR(IADO+NCMLAT),ROBSAR(IADO+NCMLON),IABOX)
        ROBSAR(IADO+NCMBOX) = REAINT(IABOX)
      ENDDO

!--------------------------------------------------------------------
!  - 2 -  Tri des observations
!         --------------------

! Allocation tableaux speciaux de "reperage"
      IOBTOT=NOBTOT-NOBSTOTHA(MYPROC)
      ALLOCATE(IMORCA(NOBTOT))
      ALLOCATE(MORDCA(IOBTOT))
      ALLOCATE(MTYPCA(IOBTOT))

! Le tri est fait par types croissants d'obs. et par numeros croissants
! de boites geographiques

      DO JO = 1 , NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        IBOX = INTREA(ROBSAR(IADO+NCMBOX))
        ISUITE(1,JO) = JO + IBOX*100000 + IOTP*100000000
        IF (JO.LE.IOBTOT) MTYPCA(JO)=IOTP
      ENDDO

      IMODE   = 0
      IRECL   = 1
      IKEYL   = 8
      IRADSIZ = 2

      CALL ORDERS(IMODE,IWORK,ISUITE,INDEX1,NOBTOT,IRECL,IKEYL,IRADSIZ)

!--------------------------------------------------------------------
!  - 3 -  Reagencement du tableau MOBPNT
!         ------------------------------

      IVAL = 100000

      DO JO = 1 , NOBTOT
        IOBPNT(JO) = MOBPNT( MOD( ISUITE(1,INDEX1(JO)) , IVAL ) )
      ENDDO
      DO JO = 1 , NOBTOT
        MOBPNT(JO) = IOBPNT(JO)
      ENDDO

!--------------------------------------------------------------------
!  - 4 -  Pour chaque type d'obs. positionnement premiere obs.
!         et nombre d'obs.
!         ----------------------------------------------------

      ITYPO = 0

      DO JO = 1 , NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        IF ( IOTP.NE.ITYPO ) THEN
          ITYPO         = IOTP
          MPROTP(ITYPO) = JO - 1
        ENDIF
        MNBOTP(IOTP) = MNBOTP(IOTP) + 1
      ENDDO

      NOBTOV = MNBOTP(NSATEM) + MNBOTP(NRARAD)
      NOBNTV = NOBTOT - NOBTOV

!--------------------------------------------------------------------
!  - 5 -  Pour chaque boite, nombre d'obs. et quantieme 1ere obs.
!         -------------------------------------------------------

      DO JTO = 1 , JPNOTP
        INOTOT = 0
        INUBAV = 0
        IF  ( MNBOTP(JTO).EQ.0 ) CYCLE

        IF ( JTO.GT.1 ) THEN
          DO JO = 1 , JTO-1
            INOTOT = INOTOT + MNBOTP(JO)
          ENDDO
        ENDIF

        DO JO = 1 , MNBOTP(JTO)
          INUMBO = INTREA(ROBSAR(MOBPNT(MPROTP(JTO)+JO)+NCMBOX))
          IF ( INUMBO.NE.INUBAV ) MPROBO(INUMBO,JTO) = INOTOT + JO
          MNBOBO(INUMBO,JTO) = MNBOBO(INUMBO,JTO) + 1
          INUBAV = INUMBO
        ENDDO

      ENDDO

!--------------------------------------------------------------------
!  - 6 -  Tri des wagons par ordre de pression decroissante
!         -------------------------------------------------

      IVG = 1
      IF ( IVG.EQ.1 ) GOTO 700

      ICOEF = 10**3

      ALLOCATE(ZOBS(MOBDD1(NCD1RM,1)))
      ALLOCATE(INDEX2(MOBDD1(NCD1RM,1)))
      ALLOCATE(IGUANE(1,MOBDD1(NCD1RM,1)))

      DO JTO = 1 , JPNOTP
        IF ( MNBOTP(JTO).EQ.0 ) CYCLE

        DO J0 = 1 , MNBOTP(JTO)
          IADO   = MOBPNT(MPROTP(JTO)+J0)
          ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
          ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
          INBWAG = INTREA(ROBSAR(IADO+NCMNLV))
          IADB   = IADO + ICMHLN

          DO J1 = 1 , INBWAG
            INIVOP = (J1-1)*ICMBLN + NCMPPP
            IF ( ROBSAR(IADB+INIVOP).EQ.RMDI ) THEN
              IGUANE(1,J1) = ICOEF + J1
            ELSE
              IGUANE(1,J1) = NINT(ROBSAR(IADB+INIVOP))*ICOEF + J1
            ENDIF
          ENDDO

          IMODE   = 0
          IRECL   = 1
          IKEYL   = 8
          IRADSIZ = 2

          CALL ORDERS(IMODE,IWORK,IGUANE,INDEX2,INBWAG,IRECL,
     &                IKEYL,IRADSIZ)

          DO J1 = INBWAG , 1 , -1
            INDIC = (MOD( IGUANE(1,INDEX2(J1)) , ICOEF )-1)*ICMBLN
            IDBO  = (INBWAG-J1) * ICMBLN
            DO J2 = 1 , ICMBLN
              ZOBS(IDBO+J2) = ROBSAR(IADB+INDIC+J2)
            ENDDO
          ENDDO

          DO J1=1,INBWAG
            IDBO = (J1-1) * ICMBLN
            IFNO = IADB + IDBO
            DO J2 = 1 , ICMBLN
              ROBSAR(IFNO+J2) = ZOBS(IDBO+J2)
            ENDDO
          ENDDO

        ENDDO

      ENDDO

      DEALLOCATE(ZOBS)
      DEALLOCATE(IGUANE,INDEX2)

!--------------------------------------------------------------------
!  - 7 -  Initialisations du tableau MAPOMM et des pointeurs NCMONM
!         et NCMESQN, puis allocation et initialisation de MUTILW
!         ---------------------------------------------------------

 700  CONTINUE

      INDTOV = 0
      INDNTV = 0
      INOWT  = 0

! Dans le cas du distribue avec plus de 1 proc, il faut redimensionner
! MAPOMM pour prendre en compte le halo qui a ete rajoute apres
! l'allocation de MAPOMM dans sualobs.
      IF ( LMESSP .AND. NPROC.GT.1 ) THEN
        DEALLOCATE(MAPOMM)
        ALLOCATE(MAPOMM(NOBTOT))
        MAPOMM(:) = 0
        IOBTOT2 = NOBTOTP(MYPROC)
        IOFF = NSTAGLOBS(MYPROC,1)
      ELSE
        IOBTOT2 = NOBTOT
      ENDIF

      DO JO = 1 , IOBTOT2
        IADO   = MOBPNT(JO)
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
        INDOBS = INTREA(ROBSAR(IADO+NCMOTP))
        INBWAG = INTREA(ROBSAR(IADO+NCMNLV))
        DO JW = 1 , INBWAG
          IADW  = IADO + ICMHLN + (JW-1)*ICMBLN
          INOWT = INOWT + 1
          ROBSAR(IADW+NCMESQN) = REAINT(INOWT)
        ENDDO

! Retrait des obs appartenant au halo dans le cas distribue
! sur plusieurs processeurs.
        IF ( LMESSP .AND. NPROC.GT.1 ) THEN
          ISTD = INTREA(ROBSAR(IADO+NCMSTD))
          IHALO = KBITLU(ISTD,9,1)
          IF (IHALO.EQ.1) CYCLE
          IJO = IBITS(ISTD,9,18)
          IF (NSELOBS(IOFF+IJO).NE.1) CYCLE
        ENDIF

        IF ( INDOBS.EQ.NSATEM .OR. INDOBS.EQ.NRARAD ) THEN
          INDTOV     = INDTOV + 1
          MAPOMM(JO) = INDTOV
        ELSE
          INDNTV     = INDNTV + 1
          MAPOMM(JO) = INDNTV
        ENDIF
        IMAPOMM = MAPOMM(JO)
        ROBSAR(IADO+NCMONM) = 1000000*IMAPOMM + JO
      ENDDO

      NMXWAG = INOWT
      ALLOCATE( MUTILW(NMXWAG) )
      MUTILW(:) = 0

!--------------------------------------------------------------------
!  - 8 -  Alimentation tableau de reperage ancien/nouvel ordre
!         ----------------------------------------------------

      DO J1 = 1 , NOBTOT
        DO J2 = 1 , NOBTOT
          IF (INDEX1(J2).EQ.J1) THEN
            IMORCA(J1)=J2
            EXIT
          ENDIF
        ENDDO
      ENDDO
! Suppression des obs du halo
      MORDCA(1:IOBTOT)=IMORCA(1:IOBTOT)

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CARACO
