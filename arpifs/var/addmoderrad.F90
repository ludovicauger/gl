SUBROUTINE ADDMODERRAD

!     Purpose.
!     --------
!       Adjoint of forcing of model fields.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 2003-01-22
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMLAP  , ONLY: NASM0, MYMS
USE YOMDIM  , ONLY: NFLEVL
USE MODEL_ERROR, ONLY: SPMODERR, NVE3GP, NVE2GP
USE SPECTRAL_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jf,ilen,js,jl,jm,im,js1,js2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDMODERRAD',0,ZHOOK_HANDLE)

DO jf=1,SPMODERR%ns2d
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      SPMODERR%SP2D(js2+js,jf)=SPMODERR%SP2D(js2+js,jf)+SPA2(js1+js,jf)
    ENDDO
  ENDDO
ENDDO

DO jf=1,SPMODERR%ns3d
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      DO jl=1,SPMODERR%NFLEVL
        SPMODERR%SP3D(jl,js2+js,jf)=SPMODERR%SP3D(jl,js2+js,jf)+SPA3(jl,js1+js,jf)
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NVE3GP>0) THEN
  CALL ABOR1('ADDMODERRAD: NVE3GP>0 not coded with GFL')
ENDIF
IF (NVE2GP>0) CALL ABOR1('ADDMODERRAD: NVE2GP>0')

IF (LHOOK) CALL DR_HOOK('ADDMODERRAD',1,ZHOOK_HANDLE)
END SUBROUTINE ADDMODERRAD
