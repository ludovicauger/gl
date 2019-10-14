SUBROUTINE DIAG_FILTER(YDGEOMETRY,YDRIP,K3D,K2D,KGRB3,KGRB2)
!-----------------------------------------------------------------------
!*** *DIAG_FILTER* ***
!
!   Purpose.
!   --------
!      Diagnose the gridpoint form of the spectral filter
! 
!   Interface.
!   ----------
!      CALL DIAG_FILTER(YDGEOMETRY,KGRB3,KGRB2)
! 
!   Explicit arguments : 
!   -------------------- 
!      YDGEOMETRY : geometry type   
!      K3D : number of 3D variables
!      K2D : number of 2D variables
!      KGRB3 : 3D GRIB indices
!      KGRB2 : 2D GRIB indices               
!
!   Reference.
!   ----------
!
!   Author.
!   -------
!    Yann Michel
! 
!   Modifications.
!   --------------
!      Original   2015-07-01
!-----------------------------------------------------------------------
USE YOMRIP  , ONLY : TRIP
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMLUN,   ONLY : NULOUT
USE YOMJG,    ONLY : JB_STRUCT
USE YOMMP0,   ONLY : MYPROC
USE YOMCT0   , ONLY : LELAM
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(IN) :: YDGEOMETRY
TYPE(TRIP)    ,INTENT(INOUT):: YDRIP
INTEGER(KIND=JPIM),INTENT(IN) :: K3D
INTEGER(KIND=JPIM),INTENT(IN) :: K2D
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB3(K3D)
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB2(K2D)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM),PARAMETER :: IOMASTER=1
INTEGER(KIND=JPIM) :: IVAR,ILEV,JKGLO,ISTC,IENDC,IBL,JROF,IGPBLKS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZTRUNCDELTA
CHARACTER(LEN=1024) :: CLFILE
REAL(KIND=JPRB),ALLOCATABLE :: ZGPVARINIT(:,:), ZSPVARINIT(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGP3FILTER(:,:,:,:), ZGP2FILTER(:,:,:)
!-----------------------------------------------------------------------
#include "ewritestd.intfb.h"
#include "writestd.intfb.h"
#include "horiz_flt.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "reespe.intfb.h"
#include "speree.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIAG_FILTER',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NMEMBERS=>JB_STRUCT%WJBCONF%N_BGMEMBERS, &
     & NPROMA=>YDDIM%NPROMA, NGPTOT=>YDGEM%NGPTOT, NSPEC2=>YDDIM%NSPEC2, &
     & NSMAX=>YDDIM%NSMAX)
!-----------------------------------------------------------------------
WRITE(NULOUT,*) '!* DIAG_FILTER :: diagnose filter shape'
IGPBLKS=(NGPTOT-1)/NPROMA+1

!* Initialization to zero
ALLOCATE(ZGPVARINIT(NGPTOT,1))
ALLOCATE(ZSPVARINIT(1,NSPEC2))
ALLOCATE(ZGP3FILTER(NPROMA,NFLEVG,K3D,IGPBLKS))
ALLOCATE(ZGP2FILTER(NPROMA,K2D,IGPBLKS))

ZGP2FILTER(:,:,:)=0.0_JPRB

DO IVAR=1,K3D
   DO ILEV=1,NFLEVG
      !* Set fields to zero
      ZGP3FILTER(:,ILEV,IVAR,:)=0.0_JPRB

      !* Set to one in first point of the domain
      IF (MYPROC==IOMASTER) ZGP3FILTER(1,ILEV,IVAR,1)=1.0_JPRB

      !* Apply spectral filters
      !* 2D to 1D
      DO JKGLO=1,NGPTOT,NPROMA
         ISTC=1
         IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
         IBL=(JKGLO-1)/NPROMA+1
         DO JROF=ISTC,IENDC
            ZGPVARINIT(JKGLO-1+JROF,1)=ZGP3FILTER(JROF,ILEV,IVAR,IBL)
         ENDDO
      ENDDO

      !* Initial variance in spectral space
      IF (LELAM) THEN
         CALL EREESPE(YDGEOMETRY,1,1,ZSPVARINIT,ZGPVARINIT)
      ELSE
         CALL REESPE(YDGEOMETRY,1,1,ZSPVARINIT,ZGPVARINIT)
      ENDIF

      !* Filtering with lengthscale proportional to vertical level
      ZTRUNCDELTA = REAL(ILEV,JPRB)/REAL(NFLEVG,JPRB)*NSMAX
      IF (IVAR == 1) WRITE (NULOUT,*) 'DIAG_FILTER:: LEV ',ILEV,' TRUNC ',ZTRUNCDELTA
      IF (IVAR == 1) THEN
         CALL HORIZ_FLT(YDGEOMETRY,ZTRUNCDELTA,ZSPVARINIT,.TRUE.)
      ELSEIF (IVAR == 2) THEN
         CALL HORIZ_FLT(YDGEOMETRY,ZTRUNCDELTA,ZSPVARINIT,.FALSE.)
      ENDIF

      !* Back to grid-point space
      IF (LELAM) THEN
         CALL ESPEREE(YDGEOMETRY,1,1,ZSPVARINIT,ZGPVARINIT)
      ELSE
         CALL SPEREE(YDGEOMETRY,1,1,ZSPVARINIT,ZGPVARINIT)
      ENDIF

      !* 1D to 2D
      DO JKGLO=1,NGPTOT,NPROMA
         ISTC=1
         IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
         IBL=(JKGLO-1)/NPROMA+1
         DO JROF=ISTC,IENDC
            ZGP3FILTER(JROF,ILEV,IVAR,IBL)=ZGPVARINIT(JKGLO-1+JROF,1)
         ENDDO
      ENDDO
   ENDDO
ENDDO

!* Write FILTER in a GRIB file
WRITE (NULOUT,*) 'Write filter in a GRIB file'
CLFILE='filter'
IF (LELAM) THEN
   CALL EWRITESTD(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,ZGP3FILTER,ZGP2FILTER,TRIM(CLFILE))
ELSE
   CALL WRITESTD(YDGEOMETRY,YDRIP,K3D,K2D,KGRB3,KGRB2,ZGP3FILTER,ZGP2FILTER,TRIM(CLFILE))
ENDIF

!* Deallocate
DEALLOCATE(ZGPVARINIT)
DEALLOCATE(ZSPVARINIT)
DEALLOCATE(ZGP3FILTER)
DEALLOCATE(ZGP2FILTER)

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DIAG_FILTER',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE DIAG_FILTER
