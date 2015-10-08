SUBROUTINE SUALDYNB(YDGEOMETRY)

!**** *SUALDYNB* - Routine to allocate space for dynamics.

!     Purpose.
!     --------
!           Allocate space for the dynamics calc.
!           Arrays which need a separate allocation in LAM model.

!**   Interface.
!     ----------
!        *CALL* *SUALDYNB*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Karim YESSAD
!        Original : 95-11-20  From SUALDYN

!     Modifications.
!     --------------
!   F. Vana and K. Yessad: modify diffusion when LSLHD=T.
!   F. Vana 15-Feb-2005: Split of the global LSLHD key.
!   K. Yessad (Dec 2005): Horizontal diffusion for stretched NH model.
!   F. Vana 08-Jun-2006 : Two new arrays for SLHD
!   K. Yessad 15-May-2006: memory optimisations for stretched geometry
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   F. Vana 13-Jan-2009 : Recognized special case LSLHD_STATIC
!   K. Yessad (July 2014): Move some variables.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LNHDYN, LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMDIMF  , ONLY : YRDIMF
USE YOMDYNA  , ONLY : LSLHD_STATIC, LSLHD_W, LSLHD_SVD, LNHX, LNH_PDVD
USE YOMDYN   , ONLY : YRDYN
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IU,IVTHS,IL

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUALDYNB',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NF3D=>YRDIMF%NF3D, &
 & NSPEC=>YDDIM%NSPEC, NSMAX=>YDDIM%NSMAX, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & LSIDG=>YRDYN%LSIDG, LSTRHD=>YRDYN%LSTRHD)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

! * Semi-implicit scheme for ARPEGE stretched geometry.
IF (LSIDG) THEN
  ALLOCATE(YRDYN%SIHEG(NFLEVG,NSPEC,3))
  IF(LLP)WRITE(IU,9) 'SIHEG    ',SIZE(YRDYN%SIHEG),SHAPE(YRDYN%SIHEG)
  ALLOCATE(YRDYN%SIHEG2(NFLEVG,NSMAX+1,2:3))
  IF(LLP)WRITE(IU,9) 'SIHEG2   ',SIZE(YRDYN%SIHEG2),SHAPE(YRDYN%SIHEG2)
  IF (LNHDYN.AND.LNH_PDVD) THEN
    ALLOCATE(YRDYN%SIHEGB(NFLEVG,NSPEC,3))
    IF(LLP)WRITE(IU,9) 'SIHEGB   ',SIZE(YRDYN%SIHEGB),SHAPE(YRDYN%SIHEGB)
    ALLOCATE(YRDYN%SIHEGB2(NFLEVG,NSMAX+1,2:3))
    IF(LLP)WRITE(IU,9) 'SIHEGB2  ',SIZE(YRDYN%SIHEGB2),SHAPE(YRDYN%SIHEGB2)
  ENDIF
ENDIF

! * Horizontal diffusion scheme.
IF (LSTRHD) THEN
  ALLOCATE(YRDYN%RDHI  (NFLEVL*NF3D+1,NSPEC,3))
  IF(LLP)WRITE(IU,9) 'RDHI     ',SIZE(YRDYN%RDHI),SHAPE(YRDYN%RDHI)

  ! * Compute the number of prognostic variables on which the HDS
  !   diffusion is applied (currently IVTHS=(IL/NFLEVL) is between 0 and 4).
  !   Value of IVTHS must be the same in SUALDYNB and SUHDU.
  IVTHS=0
  IF ((.NOT.LSLHD_STATIC).AND.LSLHD_W) IVTHS=IVTHS+2
  IF ((.NOT.LSLHD_STATIC).AND.LNHDYN.AND.LSLHD_SVD) IVTHS=IVTHS+1
  IF ((.NOT.LSLHD_STATIC).AND.LNHX.AND.LSLHD_SVD) IVTHS=IVTHS+1
  IL=IVTHS*NFLEVL
  IF(IVTHS>0) THEN
    ALLOCATE(YRDYN%RDHS  (IL,NSPEC,3))
    IF(LLP)WRITE(IU,9) 'RDHS     ',SIZE(YRDYN%RDHS),SHAPE(YRDYN%RDHS)
  ENDIF
ENDIF
ALLOCATE(YRDYN%RDIVOR(NFLEVL,0:NSMAX))
IF(LLP)WRITE(IU,9) 'RDIVOR   ',SIZE(YRDYN%RDIVOR),SHAPE(YRDYN%RDIVOR)
ALLOCATE(YRDYN%RDIDIV(NFLEVL,0:NSMAX))
IF(LLP)WRITE(IU,9) 'RDIDIV   ',SIZE(YRDYN%RDIDIV),SHAPE(YRDYN%RDIDIV)
ALLOCATE(YRDYN%RDITG (NFLEVG,0:NSMAX))
IF(LLP)WRITE(IU,9) 'RDITG    ',SIZE(YRDYN%RDITG),SHAPE(YRDYN%RDITG)
ALLOCATE(YRDYN%RDIGFL(NFLEVL,0:NSMAX,YGFL%NUMSPFLDS))
IF(LLP)WRITE(IU,9) 'RDIGFL   ',SIZE(YRDYN%RDIGFL),SHAPE(YRDYN%RDIGFL)
ALLOCATE(YRDYN%RDISP (      0:NSMAX))
IF(LLP)WRITE(IU,9) 'RDISP    ',SIZE(YRDYN%RDISP),SHAPE(YRDYN%RDISP)
IF(LNHDYN) THEN
  ALLOCATE(YRDYN%RDIPD(NFLEVL,0:NSMAX))
  IF(LLP)WRITE(IU,9) 'RDIPD    ',SIZE(YRDYN%RDIPD),SHAPE(YRDYN%RDIPD)
  ALLOCATE(YRDYN%RDIVD(NFLEVL,0:NSMAX))
  IF(LLP)WRITE(IU,9) 'RDIVD    ',SIZE(YRDYN%RDIVD),SHAPE(YRDYN%RDIVD)
ENDIF
IF((.NOT.LSLHD_STATIC).AND.LSLHD_W) THEN
  ALLOCATE(YRDYN%RDSVOR(NFLEVL,0:NSMAX))
  IF(LLP)WRITE(IU,9) 'RDSVOR   ',SIZE(YRDYN%RDSVOR),SHAPE(YRDYN%RDSVOR)
  ALLOCATE(YRDYN%RDSDIV(NFLEVL,0:NSMAX))
  IF(LLP)WRITE(IU,9) 'RDSDIV   ',SIZE(YRDYN%RDSDIV),SHAPE(YRDYN%RDSDIV)
ENDIF
IF((.NOT.LSLHD_STATIC).AND.LSLHD_SVD.AND.LNHDYN) THEN
  ALLOCATE(YRDYN%RDSVD(NFLEVL,0:NSMAX))
  IF(LLP)WRITE(IU,9) 'RDSVD    ',SIZE(YRDYN%RDSVD),SHAPE(YRDYN%RDSVD)
ENDIF

! * SLHD scheme
! ky: for SLHD.. arrays it is recommended to allocate them even if LSLHD=F,
!     to avoid false alarms in "bound checking" runs,
!     because they are passed to SLag routines via dummy arg.
ALLOCATE(YRDYN%SLHDA(NGPTOT))
ALLOCATE(YRDYN%SLHDD0(NGPTOT))

IF (YRDYN%LSETTLSVF) ALLOCATE(YRDYN%RSETTLF(NFLEVG))

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALDYNB',1,ZHOOK_HANDLE)
END SUBROUTINE SUALDYNB
