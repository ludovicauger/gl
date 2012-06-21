!OPTIONS XOPT(NOEVAL)
!-----------------------------------------------------------------------
SUBROUTINE ACRADIN(KIDIA,KFDIA,KLON,KGL1,KGL2,KTDIA,KLEV,&
 !-----------------------------------------------------------------------
 !        ENTREES
 & KRPROMA,&
 & KMODE , KFLUX , KRAD,&
 & PALBD , PALBP , PAPRS , PAPRSF, PCCO2 , PNEB,&
 & PQO3  , PAER,&
 & PCCC  , PHCC  , PLCC  , PMCC  , PTCC,&
 & PCLON , PSLON,&
 & PDELP , PEMIS , PGEMU , PMU0  , PQ   , PQSAT,&
 & PQICE , PQLI  , PITM  , PT    , PTS,&
 !        SORTIES
 & PEMTD , PEMTU , PTRSO,&
 & PFRTHC, PFRTH , PFRSOC, PFRSO,&
 ! - LOCK ARGUMENTS .
 & CDLOCK)  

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
!      2003-04, M. Bellus - input argument LDLAND removed
!                    while it is computed locally (not in APLPAR)
!      2003-10-06 Y. Bouteloup : RECMWF interface to ecmwf radiation code
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY   , ONLY : LRAYFM   ,LRAYFM15
USE YOMPRAD  , ONLY : NRIMAX

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL2 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM)               :: KRPROMA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KMODE 
INTEGER(KIND=JPIM)               :: KFLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KRAD ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALBD(KLON,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALBP(KLON,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRS(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCO2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNEB(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQO3(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAER(KLON,KLEV,5) 
REAL(KIND=JPRB)                  :: PCCC(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PHCC(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLCC(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMCC(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTCC(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLON(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSLON(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIS(KLON) 
REAL(KIND=JPRB)                  :: PGEMU(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU0(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSAT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQICE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PITM(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMTD(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMTU(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRSO(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTHC(KLON,2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOC(KLON,2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSO(KLON,KLEV+1) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
LOGICAL :: LL_LDLAND(KLON)
! - 2D (0:KLEV) FLUXES .

! PFRSO      : SHORTWAVE RADIATIVE FLUX.
! PFRTH      : LONGWAVE RADIATIVE FLUX.
! - 2D (0:1)
! PFRSOC     : SHORTWAVE CLEAR SKY RADIATIVE FLUX
! PFRTHC     : LONGWAVE CLEAR SKY RADIATIVE FLUX

! Arrays passed between RADINT and RADDIAG

! ZTH        : HALF LEVEL TEMPERATURE
! ZCTRSO     : CLEAR-SKY SHORTWAVE TRANSMISSIVITY
! ZCEMTR     : CLEAR-SKY NET LONGWAVE EMISSIVITY

REAL(KIND=JPRB) :: ZTH (KLON,KLEV+1)
REAL(KIND=JPRB) :: ZCTRSO (KLON,2),ZCEMTR (KLON,2)

REAL(KIND=JPRB) :: ZTRSOD(KLON)

! Arrays containing PROGNOSTIC OZONE MIXING RATIO for RADINT (ECMWF)
! ZECPO3    : FULL LEVEL PROGNOSTIC OZONE MIXING RATIO 

INTEGER(KIND=JPIM) :: ISPROMA, JGL, JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "recmwf.intfb.h"
#include "rfmr.intfb.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('ACRADIN',0,ZHOOK_HANDLE)
IF (CDLOCK /= 'ACRADIN') CALL ABOR1('ACRADIN:BAD NUMB OF ARGS!')

!  LAND MASK
DO JLON=KIDIA,KFDIA
  LL_LDLAND(JLON)=PITM(JLON) > 0.5_JPRB
ENDDO

!  FULL RADIATION COMPUTATIONS

ISPROMA=0
DO JGL=KGL1,KGL2
  ISPROMA=ISPROMA+NRIMAX(JGL,1)
ENDDO

IF (LRAYFM) THEN
  CALL RECMWF (KIDIA  , KFDIA  , KLON , KTDIA, KLEV,&
   & KMODE,&
   & PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB,&
   & PQO3  , PAER  , PDELP  , PEMIS , PGEMU , PMU0,&
   & PQ    , PQSAT   , PQICE  , PQLI  , PITM  , PT    , PTS,&
   & PEMTD , PEMTU , PTRSO,&
   & ZTH    , ZCTRSO, ZCEMTR, ZTRSOD,&
   & PFRTHC , PFRTH , PFRSOC, PFRSO)  
ELSEIF (LRAYFM15) THEN
  CALL RFMR &
   & ( KIDIA  , KFDIA  , KLON , KTDIA, KLEV,&
   & KMODE  , KFLUX , KRAD,&
   & PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB,&
   & PQO3   , PAER,&
   & PDELP  , PEMIS , PGEMU , PMU0  , PQ   , PQSAT,&
   & PQICE  , PQLI  , PITM  , PT    , PTS,&
   & PEMTD  , PEMTU , PTRSO,&
   & ZTH    , ZCTRSO, ZCEMTR, ZTRSOD,&
   & PFRTHC , PFRTH , PFRSOC, PFRSO)  
ENDIF

!  PERFORM RADIATION DIAGNOSTICS

!IF (LRAYFM) THEN
!  CALL RADDIAG &
!   &( KIDIA , KFDIA , KGL1  , KGL2  , KLON  , KLEV &
!   &, LDLAND &
!   &, PALBD , PALBP , PAPRS , PAPRSF, PNEB &
!   &, PCCC  , PHCC  , PLCC  , PMCC  , PTCC &
!   &, PDELP , PEMIS , PGEMU , PMU0  , PITM &
!   &, PT    , PTS   , PQICE , PQLI &
!   &, PEMTD , PEMTU , PTRSO &
!   &, PFRTHC, PFRTH , PFRSOC, PFRSO &
!   &, ZTH   , ZCTRSO, ZCEMTR  )
!ELSEIF (LRAYFM15.AND.(.NOT.LMESSP)) THEN
!  CALL RADDIAG15 &
!   &( KIDIA , KFDIA , KGL1  , KGL2  , KLON  , KLEV &
!   &, LDLAND &
!   &, PALBD , PALBP , PAPRS , PAPRSF, PNEB &
!   &, PCCC  , PHCC  , PLCC  , PMCC  , PTCC &
!   &, PDELP , PEMIS , PGEMU , PMU0  , PITM &
!   &, PT    , PTS   , PQICE , PQLI &
!   &, PEMTD , PEMTU , PTRSO &
!   &, PFRTHC, PFRTH , PFRSOC, PFRSO &
!   &, ZTH   , ZCTRSO, ZCEMTR  )
!ENDIF

IF (LHOOK) CALL DR_HOOK('ACRADIN',1,ZHOOK_HANDLE)
END SUBROUTINE ACRADIN
