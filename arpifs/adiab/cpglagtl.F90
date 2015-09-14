SUBROUTINE CPGLAGTL(YDGEOMETRY,YDGMV,KGPCOMP,&
 & PB2,YDGSGEOM,PGMV,PGMVS,PGFL,PGMVT1,PGMVT1S,PGFLT1)

!**** *CPGLAGTL* - Grid point calculations lagged part.Tan. linear.

!     Purpose.
!     --------
!           Grid point calculations lagged part.TL

!**   Interface.
!     ----------
!        *CALL* *CPGLAGTL(...)*

!        Explicit arguments :
!        --------------------

!        KGPCOMP   : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        PB2       : "SLB2" buffer.
!        YDGSGEOM  : Grid point geometry
!        PGMV      : "t-dt" and "t" GMV upper air variables.
!        PGMVS     : "t-dt" and "t" GMV surface variables.
!        PGFL      : "t-dt" and "t" GFL variables.
!        PGMVT1    : "t+dt" GMV upper air variables.
!        PGMVT1S   : "t+dt" GMV surface variables.
!        PGFLT1    : "t+dt" GFL variables.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL_TL.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!      Jean-Noel Thepaut  *ECMWF*
!      Original : 92-04-08

! Modifications
! -------------
!   C.Temperton: 01-01-26 add the case LSPRT=.TRUE.
!   R. El Khatib : 01-08-07 Pruning options
!   03-2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   08-Apr-2006 M. Jidane : Reintroduction of R dep on q varaibles under key
!   K. Yessad (Dec 2008): cleanings
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   F. Vana    19-03-2012: fix of LSPRT option (correct increments)
!   K. Yessad (Nov 2012): simplify testings.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PTRSLB2  , ONLY : YRPTRSLB2
USE YOMCST   , ONLY : RD, RV
USE YOMCT0   , ONLY : LNHDYN, LSPRT
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : YRDYN
USE YOMGSGEOM, ONLY : TGSGEOM
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2,YDGEOMETRY%YRDIM%NGPBLKS)
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM(YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM,&
 & YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM1,YDGEOMETRY%YRDIM%NGPBLKS)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IEND, ILEV, IST, JLEV, JROF, JKGLO, IBL

LOGICAL :: LLLSTEP, LLSTR, LLTF1
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZR5   ,ZR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gptf1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPGLAGTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, YQ=>YGFL%YQ, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LDRY_ECMWF=>YRDYN%LDRY_ECMWF, NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & RSTRET=>YDGEM%RSTRET, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT1=>YDGMV%YT1, &
 & MSLB2PDSI=>YRPTRSLB2%MSLB2PDSI, MSLB2Q15=>YRPTRSLB2%MSLB2Q15, &
 & MSLB2SPSI=>YRPTRSLB2%MSLB2SPSI, MSLB2T15=>YRPTRSLB2%MSLB2T15, &
 & MSLB2TSI=>YRPTRSLB2%MSLB2TSI, MSLB2USI=>YRPTRSLB2%MSLB2USI, &
 & MSLB2VDSI=>YRPTRSLB2%MSLB2VDSI, MSLB2VSI=>YRPTRSLB2%MSLB2VSI, &
 & NFLDSLB2=>YRPTRSLB2%NFLDSLB2)
!     ------------------------------------------------------------------

!*       1.    INITIAL COMPUTATIONS
!              --------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

IF(NSTEP < NSTOP2) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

LLTF1=.FALSE.
IF (NCURRENT_ITER == 0) THEN
  LLTF1=.TRUE.
ENDIF

IST=1

!     ------------------------------------------------------------------

!*       2.    LOOP ON JKGLO
!              -------------

CALL GSTATS(1008,0)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IEND,IBL,JLEV,ILEV,JROF,ZR5,ZR)
DO JKGLO=1,KGPCOMP,NPROMA

  IEND=MIN(NPROMA,KGPCOMP-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  !*    2.3   TIME FILTER (PART 1).
  !           ---------------------

  CALL GPTF1(YDGEOMETRY,YDGMV,LLTF1,IST,IEND,LLLSTEP,PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL))

  !*    2.5  TRANSFER FROM BUFFER TO T+DT ARRAYS
  !          -----------------------------------

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PGMVT1(JROF,JLEV,YT1%MU,IBL)=PGMVT1(JROF,JLEV,YT1%MU,IBL)+PB2(JROF,MSLB2USI+ILEV,IBL)
      PGMVT1(JROF,JLEV,YT1%MV,IBL)=PGMVT1(JROF,JLEV,YT1%MV,IBL)+PB2(JROF,MSLB2VSI+ILEV,IBL)
      PGMVT1(JROF,JLEV,YT1%MT,IBL)=PGMVT1(JROF,JLEV,YT1%MT,IBL)+PB2(JROF,MSLB2TSI+ILEV,IBL)
    ENDDO
    IF(LNHDYN) THEN
      DO JROF=IST,IEND
        PGMVT1(JROF,JLEV,YT1%MSPD,IBL)=PGMVT1(JROF,JLEV,YT1%MSPD,IBL)+&
         & PB2(JROF,MSLB2PDSI+ILEV,IBL)
        PGMVT1(JROF,JLEV,YT1%MSVD,IBL)=PGMVT1(JROF,JLEV,YT1%MSVD,IBL)+&
         & PB2(JROF,MSLB2VDSI+ILEV,IBL)
      ENDDO
    ENDIF
  ENDDO
  DO JROF=IST,IEND
    PGMVT1S(JROF,YT1%MSP,IBL)=PGMVT1S(JROF,YT1%MSP,IBL)+PB2(JROF,MSLB2SPSI,IBL)
  ENDDO

  IF (LSPRT) THEN
    ! Note:  Trajectories are not updated here because they are apparently of no further use.
    ! Following code doesn't reflect the NL model using GPRCPTL and GPRCP routines.
    ! It might be nice to consider an update of this old code for the future,
    ! especially when cloud variables become control variables in TL/AD model.
    DO JLEV=1,NFLEVG
      ILEV=JLEV-1
      DO JROF=IST,IEND
        ZR5=RD+(RV-RD)*PB2(JROF,MSLB2Q15+ILEV,IBL)
        IF (LDRY_ECMWF) THEN
          PGMVT1(JROF,JLEV,YT1%MT,IBL)=ZR5*PGMVT1(JROF,JLEV,YT1%MT,IBL)/RD
        ELSE
          ZR=(RV-RD)*PGFLT1(JROF,JLEV,YQ%MP1,IBL)
          PGMVT1(JROF,JLEV,YT1%MT,IBL)=(ZR5*PGMVT1(JROF,JLEV,YT1%MT,IBL)&
           & +ZR*PB2(JROF,MSLB2T15+ILEV,IBL))/RD
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  !*    2.6  DIVIDE U AND V BY MAP FACTOR
  !          ----------------------------

  IF(LLSTR) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGMVT1(JROF,JLEV,YT1%MU,IBL)=PGMVT1(JROF,JLEV,YT1%MU,IBL)/YDGSGEOM(IBL)%GM(JROF)
        PGMVT1(JROF,JLEV,YT1%MV,IBL)=PGMVT1(JROF,JLEV,YT1%MV,IBL)/YDGSGEOM(IBL)%GM(JROF)
      ENDDO
    ENDDO
  ENDIF

ENDDO ! JKGLO
!$OMP END PARALLEL DO
CALL GSTATS(1008,1)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPGLAGTL',1,ZHOOK_HANDLE)
END SUBROUTINE CPGLAGTL
