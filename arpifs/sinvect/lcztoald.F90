SUBROUTINE LCZTOALD(YDGEOMETRY,KTYPE,YD_PVIN,YD_PVOUT)

!**** *LCZTOALD*

!     Purpose.
!     --------
!           Coordinate transformation from Lanczos space to Aladin space.
!           KTYPE=1: from Lanczos to Aladin space
!           KTYPE=2: inverse
!           KTYPE=3: square of KTYPE=1
!           KTYPE=4: square of KTYPE=2

!**   Interface.
!     ----------
!        *CALL* *LCZTOALD*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation
!cf      Not implemented for distributed memory for the time being

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"
!        Aladin Technical notes (C. Fischer or G. Radnoti)

!     Author.
!     -------
!      Claude Fischer :                   *Meteo-France*
!       after routine LCZTOIFS (CY18T3)
!      Original  : 98-05-12

!     Modifications.
!     --------------
!      C. Fischer  03-03-31 Use control_vectors.
!      M.Leutbecher: 03-04-23 Bug fix
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher 15-Feb-2013 CVA_DATA
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMLAP   , ONLY : YRLAP
USE YOMCVA   , ONLY : CVA_DATA
USE SPECTRAL_FIELDS_MOD
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PVIN 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVOUT 
TYPE(SPECTRAL_FIELD) :: YL_ZSPECIN,YL_ZSPECOUT
INTEGER(KIND=JPIM) :: III,JM,JNM,IN,IM,JF
REAL(KIND=JPRB) :: ZZ
REAL(KIND=JPRB), ALLOCATABLE :: ZFACTOR(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('LCZTOALD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMP=>YDDIM%NUMP, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & MYMS=>YRLAP%MYMS, &
 & NALLMS=>YDMP%NALLMS, NPSURF=>YDMP%NPSURF, NPTRLL=>YDMP%NPTRLL, &
 & NPTRMS=>YDMP%NPTRMS, NUMLL=>YDMP%NUMLL)

IF(KTYPE < 1.OR.KTYPE > 4) THEN
  WRITE(NULOUT,'('' >> ERROR IN LCZTOALD BAD KTYPE '')')
  CALL ABOR1('LCZTOALD: ABOR1 CALLED')
ENDIF

CALL ALLOCATE_SPEC(YL_ZSPECIN,NFLEVL,NFLEVG,NUMP,MYMS,YD_PVIN%NSMAX,YD_PVIN%NMSMAX, &
  & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,YD_PVIN%NS3D,YD_PVIN%NS2D,CVA_DATA%NGRBVAR)
CALL ALLOCATE_SPEC(YL_ZSPECOUT,NFLEVL,NFLEVG,NUMP,MYMS,YD_PVIN%NSMAX,YD_PVIN%NMSMAX, &
  & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,YD_PVIN%NS3D,YD_PVIN%NS2D,CVA_DATA%NGRBVAR)

IF (.NOT.YD_PVIN%LINITCV) CALL ABOR1('LCZTOALD: No initial condition')
YL_ZSPECIN=YD_PVIN%INITCV%DATA(:)

!     1. Calculate the weighting factors
!     ----------------------------------

III=0
DO JM=1,YL_ZSPECIN%NUMP
  IM=MYMS(JM)
  DO JNM=1,YL_ZSPECIN%NCPL4M(IM)
    IN=(JNM-1)/4
    III=III+1
    ZZ=REAL(2**MIN(1,IM),JPRB)*REAL(2**MIN(1,IN),JPRB)
    IF(KTYPE == 1) THEN
      ZFACTOR(III)=SQRT( 1.0_JPRB/ZZ)
    ELSEIF(KTYPE == 2) THEN
      ZFACTOR(III)=SQRT(ZZ)
    ELSEIF(KTYPE == 3) THEN
      ZFACTOR(III)=1.0_JPRB/ZZ
    ELSEIF(KTYPE == 4) THEN
      ZFACTOR(III)=ZZ
    ENDIF
  ENDDO
ENDDO

!     2. Multiply by weighting factors
!     --------------------------------

DO JF=1,YL_ZSPECIN%NS3D
  DO JNM=1,YL_ZSPECIN%NSPEC2
    YL_ZSPECOUT%SP3D(:,JNM,JF) = ZFACTOR(JNM) * YL_ZSPECIN%SP3D(:,JNM,JF)
  ENDDO
ENDDO

DO JF=1,YL_ZSPECIN%NS2D
  DO JNM=1,YL_ZSPECIN%NSPEC2
    YL_ZSPECOUT%SP2D(JNM,JF) = ZFACTOR(JNM) * YL_ZSPECIN%SP2D(JNM,JF)
  ENDDO
ENDDO

DEALLOCATE(ZFACTOR)

YD_PVOUT%INITCV%DATA(:)=YL_ZSPECOUT
IF (YD_PVIN%NMODERR>0) YD_PVOUT%MODERR(:) = YD_PVIN%MODERR(:)
IF (YD_PVIN%LTOVSCV  ) YD_PVOUT%TOVSCV(:) = YD_PVIN%TOVSCV(:)
IF (YD_PVIN%LAM1D    ) YD_PVOUT%LAMCV (:) = YD_PVIN%LAMCV (:)
IF (YD_PVIN%NPARA>0  ) YD_PVOUT%PARAMS(:) = YD_PVIN%PARAMS(:)

CALL DEALLOCATE_SPEC(YL_ZSPECIN)
CALL DEALLOCATE_SPEC(YL_ZSPECOUT)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LCZTOALD',1,ZHOOK_HANDLE)
END SUBROUTINE LCZTOALD
