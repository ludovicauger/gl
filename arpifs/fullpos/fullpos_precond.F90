SUBROUTINE FULLPOS_PRECOND(YDGEOMETRY,YDFIELDS,YDMODEL,LDPACK,KSTEP,KSTOP,KFPLAG,LDSPECTRAL,YDSURF,PCFUBUF,PXFUBUF)

!**** *FULLPOS_PRECOND*  - Fullpos data preconditioning

!     Purpose.
!     --------
!        To precondition input data prior to Fullpos (packing, change of representation ...)

!**   Interface.
!     ----------
!        *CALL* *FULLPOS_PRECOND(...)

!        Explicit arguments :
!        --------------------
!           YDGEOMETRY : input model geometry
!           YDFIELDS : input model fields
!           LDPACK : packing/unpacking of data
!           KSTEP : current model time step
!           KSTOP : last model time step
!           KFPLAG : lagged/unlagged mode to call the post-processing (for physics)
!                    = 0 : unlagged mode
!                    = 1 : lagged mode, part 1 (physics + dynamics)
!                    = 2 : lagged mode, part 1 (lagged physics)
!           LDSPECTRAL : Use spectral data in input



!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*
!        Original : 31-Jul-2012 from PRESPFPOS

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMGFUB            , ONLY : GFUBUF  
USE YOMXFUB            , ONLY : XFUBUF
USE SPECTRAL_FIELDS_MOD
USE SURFACE_FIELDS_MIX , ONLY : TSURF, ALLO_SURF, COPY_SURF
USE YOMMCUF            , ONLY : RMCUFFP, RMCUFGP, NCUFNR
USE YOMCT0             , ONLY : LELAM

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY)   ,INTENT(IN) :: YDGEOMETRY
TYPE(FIELDS)      , INTENT(INOUT) :: YDFIELDS
TYPE(MODEL)       , INTENT(INOUT) :: YDMODEL ! INOUT because of su_surf_flds
LOGICAL           , INTENT(IN) :: LDPACK
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
INTEGER(KIND=JPIM), INTENT(IN) :: KSTOP
INTEGER(KIND=JPIM), INTENT(IN) :: KFPLAG
LOGICAL, INTENT(IN) :: LDSPECTRAL
TYPE(TSURF)       , INTENT(OUT), OPTIONAL :: YDSURF
REAL (KIND=JPRB), ALLOCATABLE, INTENT(OUT), OPTIONAL :: PCFUBUF (:,:,:) ! copy of cumulated fluxes buffer
REAL (KIND=JPRB), ALLOCATABLE, INTENT(OUT), OPTIONAL :: PXFUBUF (:,:,:) ! copy of instantaneous fluxes buffer

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JCUFNR
LOGICAL :: LLRQCFU, LLRQXFU


REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "predynfpos.intfb.h"
#include "pregpfpos.intfb.h"
#include "su_surf_flds.intfb.h"
#include "esperee.intfb.h"
#include "speree.intfb.h"

#include "abor1.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FULLPOS_PRECOND',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, NSPEC2=>YDDIM%NSPEC2)
!      -----------------------------------------------------------

IF (LDPACK) THEN
  IF (.NOT.(PRESENT(YDSURF).AND.PRESENT(PCFUBUF).AND.PRESENT(PXFUBUF))) THEN
    CALL ABOR1('FULLPOS_PRECOND : YDSURF PCFUBUF AND PXFUBUF SHOULD ALL BE PRESENT !')
  ENDIF
  ! Actually, packing should not be needed if these fields are not needed, depending of the post-processing request.
  CALL SU_SURF_FLDS(YDGEOMETRY%YRDIMV,YDSURF,YDMODEL)
  CALL ALLO_SURF(YDGEOMETRY%YRDIM,YDSURF)
  CALL COPY_SURF(YDSURF,YDFIELDS%YRSURF)
  ALLOCATE(PCFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDFIELDS%YRCFU%NFDCFU,YDGEOMETRY%YRDIM%NGPBLKS))
  ALLOCATE(PXFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDFIELDS%YRXFU%NFDXFU,YDGEOMETRY%YRDIM%NGPBLKS))
  PCFUBUF(:,:,:) = GFUBUF(:,:,:)
  PXFUBUF(:,:,:) = XFUBUF(:,:,:)
  LLRQCFU=(YDFIELDS%YRCFU%NFDCFU > 0).AND.(YDFIELDS%YRCFU%LREACFU.OR.KSTEP > 0)
  LLRQXFU=(YDFIELDS%YRXFU%NFDXFU > 0).AND.(YDFIELDS%YRXFU%LREAXFU.OR.KSTOP > 0)
  CALL PREGPFPOS(YDGEOMETRY,YDSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU,PXFUBUF,PCFUBUF,LLRQXFU,LLRQCFU)
ENDIF

IF (KFPLAG < 2) THEN

  IF (LDSPECTRAL) THEN
    ! GMV/GFL
    CALL PREDYNFPOS(YDGEOMETRY,YDMODEL%YRML_DIAG%YRMDDH,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YDFIELDS%YRGMV,YDFIELDS%YRGFL,LDPACK)
  ENDIF

  ! to be moved somewhere else later
  ! coupling-update frequency in gridpoint 
  IF (.NOT. ALLOCATED(RMCUFGP)) ALLOCATE(RMCUFGP(NGPTOT,MAX(1,NCUFNR)))
  RMCUFGP(:,:)=0._JPRB
  DO JCUFNR=1,NCUFNR
    IF (LELAM) THEN
      CALL ESPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
    ELSE
      CALL SPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
    ENDIF
  ENDDO

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FULLPOS_PRECOND',1,ZHOOK_HANDLE)
END SUBROUTINE FULLPOS_PRECOND
