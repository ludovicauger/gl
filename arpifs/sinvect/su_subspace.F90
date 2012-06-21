SUBROUTINE su_subspace

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC
USE YOMLCZ   , ONLY : N_DIM_SUBSPACE, YV_SUBSPACE
USE YOMCVA   , ONLY : YSCALPSQRT
USE YOMGRB   , ONLY : NSEC1   
USE CONTROL_VECTORS

#ifdef DOC

!**** *SU_SUBSPACE* - reads vectors in YV_SUBSPACE

!     Purpose.
!     --------
!           in order to define a projection operator used in OPK
!           The projection operator projects into
!           the orthogonal complement of span(v1...vn), where
!           v1...vn are the vectors in YV_SUBSPACE using
!           the inner product associated with the initial time
!           norm in the SV computation

!**   Interface.
!     ----------
!        *CALL* *SU_SUBSPACE

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        N_DIM_SUBSPACE

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        RDTLLCZ

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Martin Leutbecher    *ECMWF*

!     Modifications.
!     --------------
!        Original       : 04-05-07
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


TYPE(control_vector) :: YL_ZVEC

! LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: J, IOMASTER, IRET, ISUSP
INTEGER(KIND=JPIM),DIMENSION(SIZE(NSEC1))   :: ISEC1AUX 

! LOCAL REAL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "rdtllcz.intfb.h"

IF (LHOOK) CALL DR_HOOK('SU_SUBSPACE',0,ZHOOK_HANDLE)

CALL ALLOCATE_CTLVEC(YL_ZVEC)

ALLOCATE (YV_SUBSPACE(N_DIM_SUBSPACE))
DO J =1,N_DIM_SUBSPACE
  CALL ALLOCATE_CTLVEC (YV_SUBSPACE(J))
ENDDO

IOMASTER=1
IF(MYPROC == IOMASTER) THEN
  IRET=0
  CALL PBOPEN(ISUSP,'sv_subspace','R',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> Sub SU_SUBSPACE: PBOPEN FAILED on sv_subspace'')')
    WRITE(NULOUT,'(''              IRET='',I10)') IRET
    CALL ABOR1('SU_SUBSPACE: PBOPEN FAILED')
  ENDIF
ENDIF

ISEC1AUX=NSEC1  ! save GRIB header

DO J=1, N_DIM_SUBSPACE
  CALL RDTLLCZ(ISUSP,YL_ZVEC)
  !
  ! from IFS-variables to pseudo-variables 
  !   the initial time metric is the Euclidean metric.
  !   
  YL_ZVEC%data = YL_ZVEC%data * YSCALPSQRT%data
  YV_SUBSPACE(J) = YL_ZVEC
ENDDO

NSEC1=ISEC1AUX ! restore GRIB header

CALL DEALLOCATE_CTLVEC(YL_ZVEC)


IF (LHOOK) CALL DR_HOOK('SU_SUBSPACE',1,ZHOOK_HANDLE)
END SUBROUTINE su_subspace
