SUBROUTINE LCZTOIFS(KTYPE,YD_PVIN,YD_PVOUT)

!**** *LCZTOIFS*

!     Purpose.
!     --------
!           Coordinate transformation from Lanczos space to IFS space.
!           KTYPE=1: from Lanczos to IFS space
!           KTYPE=2: inverse
!           KTYPE=3: square of KTYPE=1
!           KTYPE=4: square of KTYPE=2

!**   Interface.
!     ----------
!        *CALL* *LCZTOIFS*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!      Roberto Buizza :                   *ECMWF*
!      Original  : 93-11-12

!     Modifications.
!     --------------
!      Y.Tremolet: 02-08-13 Use control_vectors.
!      M.Leutbecher: 03-04-23 Bug fix
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher 15-Feb-2013 CVA_DATA
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMMP0   , ONLY : MYSETW
USE YOMMP    , ONLY : YRMP
USE YOMCVA   , ONLY : CVA_DATA
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, DEALLOCATE_SPEC, ALLOCATE_SPEC
USE CONTROL_VECTORS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PVIN 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVOUT 
TYPE(SPECTRAL_FIELD) :: YL_ZSPECIN,YL_ZSPECOUT
REAL(KIND=JPRB) :: ZZ, ZFACTOR
INTEGER(KIND=JPIM) :: JF, JIR, JS, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('LCZTOIFS',0,ZHOOK_HANDLE)
ASSOCIATE(NPROCM=>YRMP%NPROCM)
IF(KTYPE < 1.OR.KTYPE > 4) THEN
  WRITE(NULERR,'('' >> ERROR IN LCZTOIFS: BAD KTYPE'')')
  CALL ABOR1('LCZTOIFS: ABOR1 CALLED')
ENDIF

! Case m/=0
ZZ=2.0_JPRB
IF (KTYPE == 1) THEN
  ZFACTOR=SQRT(1.0_JPRB/ZZ)
ELSEIF (KTYPE == 2) THEN
  ZFACTOR=SQRT(ZZ)
ELSEIF (KTYPE == 3) THEN
  ZFACTOR=1.0_JPRB/ZZ
ELSEIF (KTYPE == 4) THEN
  ZFACTOR=ZZ
ENDIF

CALL ALLOCATE_SPEC(YL_ZSPECIN ,YD_PVIN%NSMAX,YD_PVIN%NMSMAX, &
                 & YD_PVIN%NS3D,YD_PVIN%NS2D,CVA_DATA%NGRBVAR)
CALL ALLOCATE_SPEC(YL_ZSPECOUT,YD_PVIN%NSMAX,YD_PVIN%NMSMAX, &
                 & YD_PVIN%NS3D,YD_PVIN%NS2D,CVA_DATA%NGRBVAR)

! This limitation could be removed to allow for model error SVs
! or combined SVs. YT.
IF (.NOT.YD_PVIN%LINITCV) CALL ABOR1('LCZTOIFS: No initial condition')

YL_ZSPECIN=YD_PVIN%INITCV%DATA(:)

YL_ZSPECOUT%SP3D = ZFACTOR * YL_ZSPECIN%SP3D
YL_ZSPECOUT%SP2D = ZFACTOR * YL_ZSPECIN%SP2D

! Special case for M==0
! ---------------------
IF (MYSETW == NPROCM(0)) THEN
  ZZ=1.0_JPRB
  IF (KTYPE == 1) THEN
    ZFACTOR=SQRT(1.0_JPRB/ZZ)
  ELSEIF (KTYPE == 2) THEN
    ZFACTOR=SQRT(ZZ)
  ELSEIF (KTYPE == 3) THEN
    ZFACTOR=1.0_JPRB/ZZ
  ELSEIF (KTYPE == 4) THEN
    ZFACTOR=ZZ
  ENDIF

  DO JF=1,YL_ZSPECIN%NS3D
    DO JN=0,YL_ZSPECIN%NSMAX
      DO JIR=0,1
        JS=YL_ZSPECIN%NASM0(0)+JN*2+JIR
        YL_ZSPECOUT%SP3D(:,JS,JF) = ZFACTOR * YL_ZSPECIN%SP3D(:,JS,JF)
      ENDDO
    ENDDO
  ENDDO

  DO JF=1,YL_ZSPECIN%NS2D
    DO JN=0,YL_ZSPECIN%NSMAX
      DO JIR=0,1
        JS=YL_ZSPECIN%NASM0(0)+JN*2+JIR
        YL_ZSPECOUT%SP2D(JS,JF) = ZFACTOR * YL_ZSPECIN%SP2D(JS,JF)
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (YD_PVIN%LINITCV  ) YD_PVOUT%INITCV%DATA(:) = YL_ZSPECOUT
IF (YD_PVIN%NMODERR>0) YD_PVOUT%MODERR(:) = YD_PVIN%MODERR(:)
IF (YD_PVIN%LTOVSCV  ) YD_PVOUT%TOVSCV(:) = YD_PVIN%TOVSCV(:)
IF (YD_PVIN%LAM1D    ) YD_PVOUT%LAMCV (:) = YD_PVIN%LAMCV (:)
IF (YD_PVIN%NPARA>0  ) YD_PVOUT%PARAMS(:) = YD_PVIN%PARAMS(:)

CALL DEALLOCATE_SPEC(YL_ZSPECIN)
CALL DEALLOCATE_SPEC(YL_ZSPECOUT)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LCZTOIFS',1,ZHOOK_HANDLE)
END SUBROUTINE LCZTOIFS
