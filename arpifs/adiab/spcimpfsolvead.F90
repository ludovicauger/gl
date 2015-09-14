SUBROUTINE SPCIMPFSOLVEAD(YDGEOMETRY,LDONEM,YDLAP,PSPDIVP,PSDIVP)

!**** *SPCIMPFSOLVEAD* - CALL SIMPLICO FROM S-SPACE SPECTRAL SPACE - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCIMPFSOLVEAD(..)

!        Explicit arguments :  LDONEM  - T if only one m if processed
!                              PSDIVP  - solution
!                              PSPDIVP - right hand side

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Tomas Wilhelmsson  *ECMWF*
!         30-09-2009 Original with extracted code from spcsiad.F90

!     Modifications.
!     --------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLAP   , ONLY : TLAP
USE YOMCST   , ONLY : ROMEGA
USE YOMDYN   , ONLY : YRDYN
USE YOMRIP   , ONLY : YRRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
LOGICAL           ,INTENT(IN)    :: LDONEM 
TYPE(TLAP)        ,INTENT(IN)    :: YDLAP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDIVP(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIVP (:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZALPHA (0:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZDENIM (0:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZEPSI  (0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZFPLUS (-1:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZFMINUS(0:YDGEOMETRY%YRDIM%NSMAX+2)
REAL(KIND=JPRB) :: ZSIVP(YDGEOMETRY%YRDIMV%NFLEVL)

REAL(KIND=JPRB),ALLOCATABLE :: ZSDIVP (:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPDIVP(:,:)

INTEGER(KIND=JPIM) :: ILO, IM, ISTA, IEND, JL, JMLOC

REAL(KIND=JPRB) :: ZAL, ZBDT, ZBDT2, ZEM, ZEN, ZF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "simplico.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCIMPFSOLVEAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & RBT=>YRDYN%RBT, SIVP=>YRDYN%SIVP, &
 & RSTRET=>YDGEM%RSTRET, &
 & MYLEVS=>YDMP%MYLEVS, &
 & TDT=>YRRIP%TDT)

!     ------------------------------------------------------------------

ALLOCATE(ZSDIVP (NFLSUR,NSPEC2))
ALLOCATE(ZSPDIVP(NFLSUR,NSPEC2))

!     ------------------------------------------------------------------

!*       1.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

!*        1.1  Preliminary initialisations.

ZBDT=0.5_JPRB*TDT*RBT
ZBDT2=(ZBDT*RSTRET)**2

DO JL=1,NFLEVL
  ZSIVP(JL) = SIVP(MYLEVS(JL))
ENDDO

!*        1.2  Main calculations.

CALL GSTATS(36,2)
CALL GSTATS(87,0)
CALL TRSTOM(YDGEOMETRY,PSPDIVG=PSPDIVP,PSPDIV=ZSPDIVP,LDFULLM=LDONEM)
CALL GSTATS(87,2)
CALL GSTATS(36,3)

CALL GSTATS(1039,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JMLOC,IM,ISTA,IEND) &
!$OMP&PRIVATE(ZEM,ZAL,ILO,ZALPHA,ZDENIM,ZEPSI,ZEN,ZFPLUS,ZFMINUS)
DO JMLOC=1,NUMP

  IM=YDLAP%MYMS(JMLOC)
  ISTA=YDLAP%NASM0(IM)
  IEND=ISTA+2*(NSMAX+1-IM)-1

  !*             Set up helper arrays for implicit Coriolis.

  ZEM=REAL(IM,JPRB)
  ZAL=2.0_JPRB*ZBDT*ROMEGA*ZEM
  ILO=IM
  IF (IM == 0) THEN
    ZALPHA(0)=0.0_JPRB
    ZDENIM(0)=0.0_JPRB
    ZEPSI(0)=0.0_JPRB
    ILO=1
  ENDIF
  DO JL=ILO,NSMAX
    ZEN=REAL(JL,JPRB)
    ! !!! N.B. ZALPHA is set up with the negative of the value used in
    !     SPCSI, in order to simplify the manipulations with complex numbers
    ZALPHA(JL)=-ZAL/(ZEN*(ZEN+1.0_JPRB))
    ZDENIM(JL)=1.0_JPRB/(1.0_JPRB+ZALPHA(JL)**2)
    ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0_JPRB*ZEN*ZEN-1.0_JPRB))
  ENDDO
  ZALPHA(NSMAX+1)=0.0_JPRB
  ZDENIM(NSMAX+1)=0.0_JPRB

  IF (IM == 0) THEN
    ZFPLUS(0)=0.0_JPRB
    ZFMINUS(0)=0.0_JPRB
  ENDIF
  ZF=2.0_JPRB*ZBDT*ROMEGA
  DO JL=ILO,NSMAX-1
    ZEN=REAL(JL,JPRB)
    ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0_JPRB)
    ZFMINUS(JL)=ZF*(ZEN+1.0_JPRB)*ZEPSI(JL)/ZEN
  ENDDO
  ZEN=REAL(NSMAX,JPRB)
  ZFPLUS(NSMAX)=0.0_JPRB
  ZFMINUS(NSMAX)=ZF*(ZEN+1.0_JPRB)*ZEPSI(NSMAX)/ZEN
  ZFPLUS(NSMAX+1)=0.0_JPRB
  ZFMINUS(NSMAX+1)=0.0_JPRB
  ZFMINUS(NSMAX+2)=0.0_JPRB

  !           Solve complex pentadiagonal system

  CALL SIMPLICO(IM,NSMAX,NFLEVL,NFLSUR,ZALPHA(IM),&
   & ZDENIM(IM),ZFMINUS(IM+1),ZFPLUS(IM-1),ZSIVP,YDLAP%RLAPDI(0:),&
   & ZBDT2,ZSPDIVP(1,ISTA),ZSDIVP(1,ISTA))

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1039,1)

CALL GSTATS(36,2)
CALL GSTATS(87,3)
CALL TRMTOS(YDGEOMETRY,PSPDIV=ZSDIVP,PSPDIVG=PSDIVP,LDFULLM=LDONEM)  
CALL GSTATS(87,1)
CALL GSTATS(36,3)

!     ------------------------------------------------------------------

DEALLOCATE(ZSDIVP)
DEALLOCATE(ZSPDIVP)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPCIMPFSOLVEAD',1,ZHOOK_HANDLE)
END SUBROUTINE SPCIMPFSOLVEAD
