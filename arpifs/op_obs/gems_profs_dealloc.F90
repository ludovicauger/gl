SUBROUTINE GEMS_PROFS_DEALLOC(YDGEMSPROF5)

!****  GEMS_PROFS gets GEMS-related variables out of the GOM_PLUS
!      and puts them in GEMS format. This is its counterpart,
!      which deallocates the storage.

!      AJGDB in future it is planned to remove the YDGEMSPROF
!      type entirely and use the gom_plus directly

!      AJGDB even now, NGEMS is just the length of YDGEMSPROF and
!      nothing to do with the model variable (which we should not be
!      able to see) YGFL%NGEMS - this will need widespread changes

!        WHERE KDLEN   = FIRST DIMENSION (OBSERVATIONS)
!              YDGEMSPROF5   = GEMS PROFILES (MODEL) AT OB. POINS 

!**   MODIFICATIONS
!     -------------
!     06-May-2015   Alan Geer   First version
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF

IMPLICIT NONE

TYPE (TYPE_GEMSPROF), INTENT(INOUT), ALLOCATABLE :: YDGEMSPROF5(:,:)

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: INGEMS,JGEMS,JLEN,ILEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GEMS_PROFS_DEALLOC',0,ZHOOK_HANDLE)

! AJGDB - this is new - it's not the YGFL value anymore:
ILEN  = SIZE(YDGEMSPROF5,1)
INGEMS = SIZE(YDGEMSPROF5,2)

!AJGDB not as efficient as previous "glob" approach but ultimately type_gemsprof should disappear
DO JGEMS=1,INGEMS
  DO JLEN=1,ILEN
    DEALLOCATE(YDGEMSPROF5(JLEN,JGEMS)%MODELPROF) 
    DEALLOCATE(YDGEMSPROF5(JLEN,JGEMS)%QPROF)    
    DEALLOCATE(YDGEMSPROF5(JLEN,JGEMS)%AELIDPROF) 
  ENDDO
ENDDO

DEALLOCATE(YDGEMSPROF5)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GEMS_PROFS_DEALLOC',1,ZHOOK_HANDLE)

END SUBROUTINE GEMS_PROFS_DEALLOC
