!OPTIONS XOPT(NOEVAL)
!-----------------------------------------------------------------------
SUBROUTINE ACRADIN(KIDIA,KFDIA,KLON,KGL1,KGL2,KTDIA,KLEV &
!-----------------------------------------------------------------------
!        ENTREES
         &, KRPROMA &
         &, KMODE , KFLUX , KRAD  , KWORK &
         &, LDLAND &
         &, PALBD , PALBP , PAPRS , PAPRSF, PCCO2 , PNEB &
         &, PQO3  , PAER &
         &, PCCC  , PHCC  , PLCC  , PMCC  , PTCC &
         &, PCLON , PSLON &
         &, PDELP , PEMIS , PGEMU , PMU0  , PQ   , PQSAT &
         &, PQICE , PQLI  , PITM  , PT    , PTS   , PWORK &
!        SORTIES
         &, PEMTD , PEMTU , PTRSO &
         &, PFRTHC, PFRTH , PFRSOC, PFRSO &
! - LOCK ARGUMENTS .
         &,         CDLOCK)

!**** *ACRADIN* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE RADINT.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       RADINT LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *ACRADIN*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'APLPAR.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATRADIN (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL RADINT (calcul des flux physiques)
!        CALL RADINT15 (calcul des flux physiques : cycle 15 fige)
!        CALL RFMR     (calcul des flux physiques : cycle 15 fige DM)
!        CALL RADDIAG (diagnostics FMR)
!        CALL RADDIAG15 (diagnostics FMR : version figee cycle 15)

!     Methode.
!     --------

!     Auteur.
!     -------
!        94-01, M. Deque.

!     Modifications.
!     --------------
!        94-09, Ph. Dandin - Passage de l'ozone.
!        94-11, Ph. Dandin - Passage des aerosols.
!        95-04, Ph. Dandin - Albedos diffus/direct.
!        95-08, Ph. Dandin - Diagnostics FMR.
!        95-12, Ph. Dandin - Decoupage RADINT/RADDIAG
!        96-06, Th. Lagarde - KIDIA et KFDIA
!        96-08, Ph. Dandin - Les emissivites contiennent les flux LW
!        97-05, M. Deque (d'apres Ph. Dandin) gel de FMR               
!        98-01, M. Deque - mise en place du verrou                     
!        98-07, JPh. Piedelievre - memoire distribuee
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMPHY   , ONLY : LRAYFM   ,LRAYFM15
USE YOMPRAD  , ONLY : NRIMAX
USE YOMCT0   , ONLY : LMESSP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLUX
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KMODE
INTEGER_M :: KRAD
INTEGER_M :: KRPROMA
INTEGER_M :: KTDIA
INTEGER_M :: KWORK



LOGICAL LDLAND(KLON)
CHARACTER*7 CDLOCK
REAL_B :: PEMIS(KLON),PALBD(KLON,2),PALBP(KLON,2)
REAL_B :: PGEMU(KLON),PMU0(KLON)
REAL_B :: PCCO2
REAL_B :: PCCC(KLON),PHCC(KLON),PLCC(KLON),PMCC(KLON),PTCC(KLON)
REAL_B :: PCLON(KLON),PSLON(KLON)
REAL_B :: PTS(KLON)
REAL_B :: PT(KLON,KLEV )
REAL_B :: PDELP(KLON,KLEV )
REAL_B :: PAPRS(KLON,KLEV+1),PAPRSF(KLON,KLEV )
REAL_B :: PQ(KLON,KLEV )    ,PQSAT (KLON,KLEV )
REAL_B :: PQICE(KLON,KLEV)  ,PQLI  (KLON,KLEV )
REAL_B :: PITM(KLON)
REAL_B :: PNEB(KLON,KLEV )
REAL_B :: PQO3(KLON,KLEV)
REAL_B :: PAER(KLON,KLEV,5)
REAL_B :: PWORK(KWORK)

! - 2D (0:KLEV) FLUXES .

! PFRSO      : SHORTWAVE RADIATIVE FLUX.
! PFRTH      : LONGWAVE RADIATIVE FLUX.
REAL_B :: PFRSO(KLON,KLEV+1)
REAL_B :: PFRTH(KLON,KLEV+1)

! - 2D (0:1)
! PFRSOC     : SHORTWAVE CLEAR SKY RADIATIVE FLUX
! PFRTHC     : LONGWAVE CLEAR SKY RADIATIVE FLUX

REAL_B :: PFRTHC(KLON,2)
REAL_B :: PFRSOC(KLON,2)

! Arrays passed between RADINT and RADDIAG

! ZTH        : HALF LEVEL TEMPERATURE
! ZCTRSO     : CLEAR-SKY SHORTWAVE TRANSMISSIVITY
! ZCEMTR     : CLEAR-SKY NET LONGWAVE EMISSIVITY

REAL_B :: ZTH (KLON,KLEV+1)
REAL_B :: ZCTRSO (KLON,2),ZCEMTR (KLON,2)

REAL_B :: ZTRSOD(KLON)

REAL_B :: PEMTD(KLON,KLEV+1),PEMTU(KLON,KLEV+1)
REAL_B :: PTRSO(KLON,KLEV+1)

! Arrays containing PROGNOSTIC OZONE MIXING RATIO for RADINT (ECMWF)
! ZECPO3    : FULL LEVEL PROGNOSTIC OZONE MIXING RATIO 

REAL_B ::  ZECPO3(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISPROMA, JGL

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (CDLOCK /= 'ACRADIN') CALL ABOR1('ACRADIN:BAD NUMB OF ARGS!')

!  FULL RADIATION COMPUTATIONS

ISPROMA=0
DO JGL=KGL1,KGL2
  ISPROMA=ISPROMA+NRIMAX(JGL,1)
ENDDO

IF (LRAYFM) THEN
  CALL RADINT &
   &( KIDIA  , KFDIA , KGL1   , KGL2   , KLON &
   &, KTDIA  , KLEV  , KRPROMA, ISPROMA, KMODE , KFLUX , KRAD &
   &, LDLAND &
   &, PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB &
   &, PQO3   , PAER &
   &, PCLON  , PSLON &
   &, PDELP  , PEMIS , PGEMU , PMU0  , PQ &
   &, PQSAT  , PQICE , PQLI  , PITM  , PT &
   &, ZECPO3 &
   &, PTS    , PWORK , KWORK &
   &, PEMTD  , PEMTU , PTRSO &
   &, ZTH    , ZCTRSO, ZCEMTR, ZTRSOD)
ELSEIF (LRAYFM15) THEN
  IF (LMESSP) THEN
    CALL RFMR &
     &( KIDIA  , KFDIA  , KLON , KTDIA, KLEV &
     &, KMODE  , KFLUX , KRAD &
     &, PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB &
     &, PQO3   , PAER &
     &, PDELP  , PEMIS , PGEMU , PMU0  , PQ   , PQSAT &
     &, PQICE  , PQLI  , PITM  , PT    , PTS &
     &, PEMTD  , PEMTU , PTRSO &
     &, ZTH    , ZCTRSO, ZCEMTR, ZTRSOD &
     &, PFRTHC , PFRTH , PFRSOC, PFRSO)
  ELSE
    CALL RADINT15 &
     &( KIDIA , KFDIA  , KGL1  , KGL2  , KLON , KTDIA, KLEV &
     &, KRPROMA, ISPROMA &
     &, KMODE  , KFLUX , KRAD &
     &, LDLAND &
     &, PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB &
     &, PQO3   , PAER &
     &, PCLON  , PSLON &
     &, PDELP  , PEMIS , PGEMU , PMU0  , PQ   , PQSAT &
     &, PQICE  , PQLI  , PITM  , PT    , PTS  , PWORK, KWORK &
     &, PEMTD  , PEMTU , PTRSO &
     &, ZTH    , ZCTRSO, ZCEMTR, ZTRSOD)
  ENDIF
ENDIF

!  PERFORM RADIATION DIAGNOSTICS

IF (LRAYFM) THEN
  CALL RADDIAG &
   &( KIDIA , KFDIA , KGL1  , KGL2  , KLON  , KLEV &
   &, LDLAND &
   &, PALBD , PALBP , PAPRS , PAPRSF, PNEB &
   &, PCCC  , PHCC  , PLCC  , PMCC  , PTCC &
   &, PDELP , PEMIS , PGEMU , PMU0  , PITM &
   &, PT    , PTS   , PQICE , PQLI &
   &, PEMTD , PEMTU , PTRSO &
   &, PFRTHC, PFRTH , PFRSOC, PFRSO &
   &, ZTH   , ZCTRSO, ZCEMTR  )
ELSEIF (LRAYFM15.AND.(.NOT.LMESSP)) THEN
  CALL RADDIAG15 &
   &( KIDIA , KFDIA , KGL1  , KGL2  , KLON  , KLEV &
   &, LDLAND &
   &, PALBD , PALBP , PAPRS , PAPRSF, PNEB &
   &, PCCC  , PHCC  , PLCC  , PMCC  , PTCC &
   &, PDELP , PEMIS , PGEMU , PMU0  , PITM &
   &, PT    , PTS   , PQICE , PQLI &
   &, PEMTD , PEMTU , PTRSO &
   &, PFRTHC, PFRTH , PFRSOC, PFRSO &
   &, ZTH   , ZCTRSO, ZCEMTR  )
ENDIF

RETURN
END SUBROUTINE ACRADIN
