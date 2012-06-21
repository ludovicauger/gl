SUBROUTINE ADDFORCINGAD(PA,YDSPF,YDGPF)

!     Purpose.
!     --------
!       Adjoint of forcing model state.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 21-Jul-2004
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMLAP  , ONLY: NASM0, MYMS
USE YOMLUN  , ONLY: NULERR
USE YOMGFL  , ONLY: GFL
USE YOM_YGFL, ONLY: YGFL, YGFLC
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

REAL(KIND=JPRB), INTENT(IN) :: PA
TYPE(SPECTRAL_FIELD) , INTENT(INOUT) :: YDSPF
TYPE(GRIDPOINT_FIELD), INTENT(INOUT) :: YDGPF

INTEGER(KIND=JPIM) :: jj,jf,js,jl,jm,im,js1,js2,ig,jg,ii,jb,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDFORCINGAD',0,ZHOOK_HANDLE)

DO jf=1,YDSPF%NS2D
  DO jm=1,YDSPF%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=YDSPF%NASM0(im)
    ilen=2*(YDSPF%NSMAX-im+1)
    DO js=0,ilen-1
      YDSPF%SP2D(js2+js,jf)=YDSPF%SP2D(js2+js,jf)+pa*SPA2(js1+js,jf)
    ENDDO
  ENDDO
ENDDO

DO jf=1,YDSPF%NS3D
  DO jm=1,YDSPF%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=YDSPF%NASM0(im)
    ilen=2*(YDSPF%NSMAX-im+1)
    DO js=0,ilen-1
      DO jl=1,YDSPF%NFLEVL
        YDSPF%SP3D(jl,js2+js,jf)=YDSPF%SP3D(jl,js2+js,jf)+pa*SPA3(jl,js1+js,jf)
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (YDGPF%NG2D>0) CALL ABOR1('ADDFORCINGAD: NVE2GP>0')

DO jf=1,YDGPF%NG3D
  ig=0
  ii=0
  DO WHILE (ii<YGFL%NUMFLDS .AND. ig==0)
    ii=ii+1
    IF (YGFLC(ii)%IGRBCODE == YDGPF%NGRIB3(jf)) ig=ii
  ENDDO

  IF (ig>0) THEN
    jg=YGFLC(ig)%MP
    DO jb=1,YDGPF%NGPBLKS
      ilen=MIN(YDGPF%NPROMA, YDGPF%NGPTOT-(jb-1)*YDGPF%NPROMA)
      DO jl=1,YDGPF%NFLEVG
        DO jj=1,ilen
          YDGPF%GP3D(jj,jl,jf,jb)=YDGPF%GP3D(jj,jl,jf,jb)+pa*GFL(jj,jl,jg,jb)
        ENDDO
      ENDDO
    ENDDO
  ELSE
    write(NULERR,*)'ADDFORCINGAD: Field',YDGPF%NGRIB3(jf),'not found'
    CALL ABOR1('ADDFORCINGAD: Field not found in GFL')
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('ADDFORCINGAD',1,ZHOOK_HANDLE)
END SUBROUTINE ADDFORCINGAD
