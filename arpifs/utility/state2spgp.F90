SUBROUTINE STATE2SPGP(YDSPEC,YDGRID)

!     Purpose.
!     --------
!       Copy global state vector from SPA2, SPA3 and GFL to 
!       flexible spectral and grid point fields.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 01-Apr-2004
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDIM  , ONLY: NS3D, NS2D, NSMAX
USE YOMGEM  , ONLY: NGPTOT
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMLUN  , ONLY: NULERR
USE YOMGFL  , ONLY: GFL
USE YOM_YGFL, ONLY: YGFL, YGFLC
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(SPECTRAL_FIELD) , INTENT(INOUT) :: YDSPEC
TYPE(GRIDPOINT_FIELD), INTENT(INOUT) :: YDGRID

INTEGER(KIND=JPIM) :: jf,js,jl,ig,jg,ii,jb,jj,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STATE2SPGP',0,ZHOOK_HANDLE)

IF (YDSPEC%NS2G >NS2D) CALL ABOR1('STATE2SPGP: Error NS2D') ! SPOROG
IF (YDSPEC%NS3D/=NS3D) CALL ABOR1('STATE2SPGP: Error NS3D')
IF (YDGRID%NG2D>0)            CALL ABOR1('STATE2SPGP: Error NG2D')
IF (YDGRID%NG3D>YGFL%NUMFLDS) CALL ABOR1('STATE2SPGP: Error NG3D')
IF (YDSPEC%NSMAX/=NSMAX)   CALL ABOR1('STATE2SPGP: Error resolution SP')
IF (YDGRID%NGPTOT/=NGPTOT) CALL ABOR1('STATE2SPGP: Error resolution GP')

DO jf=1,YDSPEC%NS2D
  DO js=1,YDSPEC%NSPEC2
    YDSPEC%SP2D(js,jf)=SPA2(js,jf)
  ENDDO
ENDDO

DO jf=1,YDSPEC%NS3D
  DO js=1,YDSPEC%NSPEC2
    DO jl=1,YDSPEC%NFLEVL
      YDSPEC%SP3D(jl,js,jf)=SPA3(jl,js,jf)
    ENDDO
  ENDDO
ENDDO

DO jf=1,YDGRID%NG3D
  ig=0
  ii=0
  DO WHILE (ii<YGFL%NUMFLDS .AND. ig==0)
    ii=ii+1
    IF (YGFLC(ii)%IGRBCODE == YDGRID%NGRIB(jf)) ig=ii
  ENDDO
  IF (ig==0) THEN
    write(NULERR,*)'STATE2SPGP: Field',YDGRID%NGRIB(jf),'not found'
    CALL ABOR1('STATE2SPGP: Field not found in GFL')
  ENDIF

  jg=YGFLC(ig)%MP
  DO jb=1,YDGRID%NGPBLKS
    ilen=MIN(YDGRID%NPROMA, YDGRID%NGPTOT-(jb-1)*YDGRID%NPROMA)
    DO jl=1,YDGRID%NFLEVG
      DO jj=1,ilen
        YDGRID%GP3D(jj,jl,jf,jb)=GFL(jj,jl,jg,jb)
      ENDDO
    ENDDO
  ENDDO
ENDDO
CALL HUGIFY_ENDGRID(YDGRID)

IF (LHOOK) CALL DR_HOOK('STATE2SPGP',1,ZHOOK_HANDLE)
END SUBROUTINE STATE2SPGP
