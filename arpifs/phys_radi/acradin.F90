!OPTIONS XOPT(NOEVAL)
!-----------------------------------------------------------------------
SUBROUTINE ACRADIN(YDDIMV,KIDIA,KFDIA,KLON,KLEV,&
 !-----------------------------------------------------------------------
 !        ENTREES
 & KMODE ,&
 & PALBD , PALBP , PAPRS , PAPRSF, PCCO2 , PNEB,&
 & PQO3  , PAER,&
 & PDELP , PEMIS , PMU0  , PQ   , PQSAT,&
 & PQICE , PQLI  , PS    , PRR  , PLSM , PT    , PTS,&
 !        SORTIES
 & PEMTD , PEMTU , PTRSO,&
 & PFRTHC, PFRTH , PFRSOC, PFRSO,PSFSWDIR,PSFSWDIF,&
 & PFSDNN, PFSDNV, PCTRSO, PCEMTR, PTRSOD,&
 & PTRSODIR, PTRSODIF,&
 ! - LOCK ARGUMENTS .
 & PPIZA_DST,PCGA_DST,PTAUREL_DST,PAERINDS,&
 & PGELAM, PGEMU)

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

!     Methode.
!     --------

!     Auteur.
!     -------
!      94-01, M. Deque.

!     Modifications.
!     --------------
!      2003-04, M. Bellus - input argument LDLAND removed
!      2003-10-06 Y. Bouteloup : RECMWF interface to ecmwf radiation code
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      04-07, F. Bouyssel - Use 6 aerosols & NSW
!      2004-09-16 Y. Seity : 4 new arguments for AROME 
!      04-07, F. Bouyssel - Use 6 aerosols & NSW
!      05-10, F. Bouyssel - 3 New arguments PCTRSO,PCEMTR,PTRSOD
!      2005-10-10 Y. Seity : 3 optional arguments for dust optical properties 
!      2005-12, A. ALias - Use 6 aerosols in call RFMR
!      K. Yessad (Jul 2009): remove CDLOCK + some cleanings
!      K.Yessad (Dec 2010): cleanings in FMR15
!      2010-12, B. Decharme et A. Voldoire - SURFEX coupling
!      2011-02, B. Decharme et A. Voldoire - cleanning and SURFEX coupling
!      2010-02, A.Alias - Modification of the RFMR interface - 
!                         Clear Sky radiative fluxes are now computed in radhead15
!                         O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY   , ONLY : YRPHY
USE YOERAD   , ONLY : YRERAD

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMODE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALBD(KLON,YRERAD%NSW) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALBP(KLON,YRERAD%NSW) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRS(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCO2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNEB(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQO3(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAER(KLON,KLEV,6) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAERINDS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU0(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSAT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQICE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPIZA_DST(KLON,KLEV,YRERAD%NSW)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCGA_DST(KLON,KLEV,YRERAD%NSW)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAUREL_DST(KLON,KLEV,YRERAD%NSW)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PS(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRR(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMTD(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMTU(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRSO(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTHC(KLON,2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOC(KLON,2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSO(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSFSWDIR(KLON,YRERAD%NSW)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSFSWDIF(KLON,YRERAD%NSW) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFSDNN(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFSDNV(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTRSO(KLON,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCEMTR(KLON,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRSOD(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRSODIR(KLON,YRERAD%NSW)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRSODIF(KLON,YRERAD%NSW) 

!-----------------------------------------------------------------------
! - 2D (0:KLEV) FLUXES .

! PFRSO      : SHORTWAVE RADIATIVE FLUX.
! PFRTH      : LONGWAVE RADIATIVE FLUX.
! - 2D (0:1)
! PFRSOC     : SHORTWAVE CLEAR SKY RADIATIVE FLUX
! PFRTHC     : LONGWAVE CLEAR SKY RADIATIVE FLUX

! Arrays passed between RADINT and RADDIAG

! ZTH        : HALF LEVEL TEMPERATURE

REAL(KIND=JPRB) :: ZTH (KLON,KLEV+1)

! Arrays containing PROGNOSTIC OZONE MIXING RATIO for RADINT (ECMWF)
! ZECPO3    : FULL LEVEL PROGNOSTIC OZONE MIXING RATIO 

INTEGER(KIND=JPIM) :: JGL, JLON, JLEV
REAL(KIND=JPRB) :: ZAER(KLON,KLEV,6) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 2D (0:KLEV) FLUXES .
! ZFRSO      : SHORTWAVE RADIATIVE FLUX.
! ZFRTH      : LONGWAVE RADIATIVE FLUX.
REAL(KIND=JPRB) :: ZFRSO(KLON,KLEV+1) 
REAL(KIND=JPRB) :: ZFRTH(KLON,KLEV+1) 
! - 2D (0:1)
! ZFRSOC     : SHORTWAVE CLEAR SKY RADIATIVE FLUX
! ZFRTHC     : LONGWAVE CLEAR SKY RADIATIVE FLUX
REAL(KIND=JPRB) :: ZFRSOC(KLON,2)
REAL(KIND=JPRB) :: ZFRTHC(KLON,2)
REAL(KIND=JPRB) :: ZCTRSO(KLON,2)
REAL(KIND=JPRB) :: ZCEMTR(KLON,2)

!-----------------------------------------------------------------------

#include "recmwf.intfb.h"
#include "rfmr.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACRADIN',0,ZHOOK_HANDLE)
ASSOCIATE(LRAYFM=>YRPHY%LRAYFM, LRAYFM15=>YRPHY%LRAYFM15, &
  & NSW=>YRERAD%NSW)
!-----------------------------------------------------------------------

!  AEROSOLS FOR LRAYFM15
DO JGL=1,6
  DO JLEV=1,KLEV
    DO JLON=KIDIA,KFDIA
      ZAER(JLON,JLEV,JGL)=PAER(JLON,JLEV,JGL)
    ENDDO
  ENDDO
ENDDO

IF (LRAYFM) THEN
  CALL RECMWF(YDDIMV,KIDIA  , KFDIA  , KLON , KLEV,&
   & KMODE,&
   & PALBD  , PALBP , PAPRS  , PAPRSF, PCCO2 , PNEB  ,&
   & PQO3   , PAER  , PDELP  , PEMIS , PMU0  ,&
   & PQ     , PQSAT , PQICE  , PQLI  , PLSM  , PT    , PTS,&
   & PEMTD  , PEMTU , PTRSO  , PS, PRR,&
   & ZTH    , PCTRSO, PCEMTR , PTRSOD, PGELAM, PGEMU,&
   & PFRTHC , PFRTH , PFRSOC, PFRSO, PSFSWDIR, PSFSWDIF,&
   & PFSDNN, PFSDNV , PTRSODIR, PTRSODIF,&
   & PPIZA_DST,PCGA_DST,PTAUREL_DST,PAERINDS)
ELSEIF (LRAYFM15) THEN
  DO JLEV=1,KLEV+1
    DO JLON=KIDIA,KFDIA
      PCEMTR(JLON,JLEV)=0.0_JPRB
      PCTRSO(JLON,JLEV)=0.0_JPRB
    ENDDO
  ENDDO
  CALL RFMR&
   & ( KIDIA  , KFDIA  , KLON , KLEV,&
   & KMODE  ,&
   & PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB,&
   & PQO3   , ZAER,&
   & PDELP  , PEMIS , PMU0  , PQ   , PQSAT,&
   & PQICE  , PQLI  , PT    , PTS,&
   & PEMTD  , PEMTU , PTRSO,&
   & ZTH    , ZCTRSO, ZCEMTR, PTRSOD,&
   & ZFRTHC , ZFRTH , ZFRSOC, ZFRSO)  
   DO JLON=KIDIA,KFDIA
     PCEMTR(JLON,1) = ZCEMTR(JLON,1)
     PCEMTR(JLON,KLEV+1) = ZCEMTR(JLON,2)
     PCTRSO(JLON,1) = ZCTRSO(JLON,1)
     PCTRSO(JLON,KLEV+1) = ZCTRSO(JLON,2)
   ENDDO
ENDIF

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ACRADIN',1,ZHOOK_HANDLE)
END SUBROUTINE ACRADIN
