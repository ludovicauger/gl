SUBROUTINE SUOROG(YDGEOMETRY,PSPOR)

!**** *SUOROG*  - Routine to initialize the grid-point orography fields.

!     Purpose.
!     --------
!           Initialize the grid-point orography fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUOROG(.....)*

!        Explicit arguments :
!        --------------------
!          INPUT:
!            PSPOR   - spectral orography field

!        Implicit arguments :
!        --------------------
!        The grid-point fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      David Dent *ECMWF*
!      Original : 92-05-19

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TOROG
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE TYPE_GEOMETRY , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMOROG  , ONLY : YROROG
USE YOMCT0   , ONLY : LNHDYN, LELAM

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PSPOR(YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB), ALLOCATABLE :: ZREEL(:), ZU(:), ZV(:), ZDIV(:), ZSWORK(:)

REAL(KIND=JPRB) :: ZZOROG    (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGL   (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGM   (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGLL  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGMM  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGLM  (YDGEOMETRY%YRGEM%NGPTOT)

INTEGER(KIND=JPIM) :: JROF, JSE
INTEGER(KIND=JPIM) :: JKGLO, IEND, IBL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "reespe.intfb.h"
#include "speree.intfb.h"
#include "speuv.intfb.h"
#include "sueorog.intfb.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZE GRIDPOINT OROGRAPHY.
!              -------------------------------

!*       1.1   PLANE GEOMETRY.

IF (LHOOK) CALL DR_HOOK('SUOROG',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NGPTOT=>YDGEM%NGPTOT)
IF (LELAM) THEN
  CALL SUEOROG(YDGEOMETRY,PSPOR)
ELSE

!*       1.2   SPHERICAL GEOMETRY.

!*       1.2.1   ALLOCATIONS.

  ALLOCATE(ZREEL(NGPTOT))
  ALLOCATE(ZU(NGPTOT))
  ALLOCATE(ZV(NGPTOT))
  ALLOCATE(ZDIV(NSPEC2))
  ALLOCATE(ZSWORK(NSPEC2))

!*       1.2.2   INITIALIZE GRIDPOINT OROGRAPHY

  CALL SPEREE(YDGEOMETRY,1,1,PSPOR,ZREEL)
  DO JROF=1,NGPTOT
    ZZOROG(JROF) = ZREEL(JROF)
  ENDDO

!*       1.2.3   COMPUTE FIRST ORDER DERIVATIVES OF OROGRAPHY.

  DO JSE=1,NSPEC2
    ZDIV(JSE)=0.0_JPRB
  ENDDO

  CALL SPEUV(YDGEOMETRY,ZDIV,PSPOR,ZU,ZV,1,1,2)

  DO JROF =1,NGPTOT
    ZZOROGL(JROF) = ZU(JROF)
    ZZOROGM(JROF) = ZV(JROF)
  ENDDO

  ALLOCATE(YROROG(NGPBLKS))
  DO JKGLO=1,NGPTOT,NPROMA
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    ALLOCATE(YROROG(IBL)%OROG (1:IEND))
    ALLOCATE(YROROG(IBL)%OROGL(1:IEND))
    ALLOCATE(YROROG(IBL)%OROGM(1:IEND))
    YROROG(IBL)%OROG (1:IEND)=ZZOROG (JKGLO:JKGLO+IEND-1)
    YROROG(IBL)%OROGL(1:IEND)=ZZOROGL(JKGLO:JKGLO+IEND-1)
    YROROG(IBL)%OROGM(1:IEND)=ZZOROGM(JKGLO:JKGLO+IEND-1)
  ENDDO

!*       1.2.4   COMPUTE SOME SECOND ORDER DERIVATIVES OF OROGRAPHY FOR NH.

  IF(LNHDYN) THEN

!       * orogll, oroglm.
    CALL REESPE(YDGEOMETRY,1,1,ZSWORK,ZU)
    CALL SPEUV(YDGEOMETRY,ZDIV,ZSWORK,ZU,ZREEL,1,1,2)

    DO JROF =1,NGPTOT
      ZZOROGLL(JROF) = ZU(JROF)
      ZZOROGLM(JROF) = ZREEL(JROF)
    ENDDO

!       * orogmm:
    CALL REESPE(YDGEOMETRY,1,1,ZSWORK,ZV)
    CALL SPEUV(YDGEOMETRY,ZDIV,ZSWORK,ZU,ZV,1,1,2)
    DO JROF =1,NGPTOT
      ZZOROGMM(JROF) = ZV(JROF)
    ENDDO

  ENDIF
  DO JKGLO=1,NGPTOT,NPROMA
    IF(LNHDYN) THEN
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    ELSE
      IEND=1
    ENDIF
    IBL=(JKGLO-1)/NPROMA+1
    ALLOCATE(YROROG(IBL)%OROGLL(1:IEND))
    ALLOCATE(YROROG(IBL)%OROGLM(1:IEND))
    ALLOCATE(YROROG(IBL)%OROGMM(1:IEND))
    IF(LNHDYN) THEN
      YROROG(IBL)%OROGLL(1:IEND)=ZZOROGLL(JKGLO:JKGLO+IEND-1)
      YROROG(IBL)%OROGLM(1:IEND)=ZZOROGLM(JKGLO:JKGLO+IEND-1)
      YROROG(IBL)%OROGMM(1:IEND)=ZZOROGMM(JKGLO:JKGLO+IEND-1)
    ENDIF
  ENDDO

!*       1.2.5   DEALLOCATIONS.

  DEALLOCATE(ZREEL)
  DEALLOCATE(ZU)
  DEALLOCATE(ZV)
  DEALLOCATE(ZDIV)
  DEALLOCATE(ZSWORK)
ENDIF
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUOROG',1,ZHOOK_HANDLE)
END SUBROUTINE SUOROG

