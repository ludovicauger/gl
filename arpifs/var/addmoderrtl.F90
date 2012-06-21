SUBROUTINE ADDMODERRTL

!     Purpose.
!     --------
!       Linear forcing of model fields.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 2003-01-22
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write and adapt to GFL
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMLAP  , ONLY: NASM0, MYMS
USE YOMLUN  , ONLY: NULERR
USE YOMCT0  , ONLY: LIFSMIN
USE YOMGFL  , ONLY: GFL
USE YOM_YGFL, ONLY: YGFL, YGFLC
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jf,js,jl,jm,im,js1,js2,ig,jg,ii,jb,ilen,jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDMODERRTL',0,ZHOOK_HANDLE)

DO jf=1,SPMODERR%NS2D
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      SPA2(js1+js,jf)=SPA2(js1+js,jf)+SPMODERR%SP2D(js2+js,jf)
    ENDDO
  ENDDO
ENDDO

DO jf=1,SPMODERR%NS3D
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      DO jl=1,SPMODERR%NFLEVL
        SPA3(jl,js1+js,jf)=SPA3(jl,js1+js,jf)+SPMODERR%SP3D(jl,js2+js,jf) 
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (GPMODERR%NG2D>0) CALL ABOR1('ADDMODERRTL: NVE2GP>0')
IF (LIFSMIN.AND.GPMODERR%NG3D>0) &
  & CALL ABOR1('ADDMODERRTL: NVE3GP>0 in minimisation')

DO jf=1,GPMODERR%NG3D
  ig=0
  ii=0
  DO WHILE (ii<YGFL%NUMFLDS .AND. ig==0)
    ii=ii+1
    IF (YGFLC(ii)%IGRBCODE == GPMODERR%NGRIB(jf)) ig=ii
  ENDDO

  IF (ig>0) THEN
    jg=YGFLC(ig)%MP
    DO jb=1,GPMODERR%NGPBLKS
      ilen=MIN(GPMODERR%NPROMA, GPMODERR%NGPTOT-(jb-1)*GPMODERR%NPROMA)
      DO jl=1,GPMODERR%NFLEVG
        DO jj=1,ilen
          GFL(jj,jl,jg,jb) = GFL(jj,jl,jg,jb) + GPMODERR%GP3D(jj,jl,jf,jb)
        ENDDO
      ENDDO
    ENDDO
  ELSE
    write(NULERR,*)'ADDMODERRTL: Field',GPMODERR%NGRIB(jf),'not found'
    CALL ABOR1('ADDMODERRTL: Field not found in GFL')
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('ADDMODERRTL',1,ZHOOK_HANDLE)
END SUBROUTINE ADDMODERRTL
