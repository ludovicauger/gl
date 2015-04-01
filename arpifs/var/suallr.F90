SUBROUTINE SUALLR

!**** *SUALLR * - Allocate additional space for first guess.

!     Purpose.
!     --------
!           Allocate space for the grid-point and spectral first guess.
!           Compute the absolute address for each field for future use
!           in POINTER statements.

!**   Interface.
!     ----------
!        *CALL* *SUALLR*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        ALLOCA - from Memory Manager

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*  88-05-19

!     Modifications.
!     --------------
!      M.Hamrud   : 03-08-01 - GFL introduction
!      C. Fischer : 03-09-30 - introduce Aladin mean wind
!      M.Hamrud   : 01-Oct-2003 CY28 Cleaning
!      M. Jidane  : 06-04-2006 - CY31 Phasing
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM, NCONF
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLUN   , ONLY : NULOUT
USE YOMSPJB  , ONLY : SPA7, GP7A3
USE YOMJG    , ONLY : JB_STRUCT
USE YOMGRIB  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JFIELD, IDIM_SP7A2, IDIM_SP7A3, IDIM_GP7A3, IPTBG, i2d, i3d
INTEGER(KIND=JPIM), ALLOCATABLE :: IGRIB(:)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

!*       1.1   ALL FIELDS.
IF (LHOOK) CALL DR_HOOK('SUALLR',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, &
 & NSPEC2=>YRDIM%NSPEC2, NMSMAX=>YRDIM%NMSMAX, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR)

IF (NCONF==131 .OR. NCONF/100==4 .OR. NCONF/100==5 .OR. NCONF/100==6 .OR. NCONF/100==8) THEN

  IDIM_SP7A2=0
  IDIM_SP7A3=0
  IDIM_GP7A3=0

  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IDIM_SP7A2=MAX(IDIM_SP7A2,JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN
      IDIM_SP7A3=MAX(IDIM_SP7A3,JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
      IDIM_SP7A3=MAX(IDIM_SP7A3,JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
      IDIM_GP7A3=MAX(IDIM_GP7A3,JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG)
    ELSE
      CALL ABOR1 ('THIS SHOULD NEVER HAPPEN')
    ENDIF
  ENDDO

  ALLOCATE(GP7A3(NPROMA,NFLEVG,IDIM_GP7A3,NGPBLKS))
  WRITE(NULOUT,9990) 'GP7A3    ',SIZE(GP7A3    ),SHAPE(GP7A3    )

  ALLOCATE(IGRIB(IDIM_SP7A3+IDIM_SP7A2))
  i3d=0
  i2d=IDIM_SP7A3

  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTBG=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
      i3d = i3d + 1
      IGRIB(i3d) = NGRBVO
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
      i3d = i3d + 1
      IGRIB(i3d) = NGRBD
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      i3d = i3d + 1
      IGRIB(i3d) = NGRBT
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
      i2d = i2d + 1
      IGRIB(i2d) = NGRBLNSP
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
        i3d = i3d + 1
        IGRIB(i3d) = NGRBQ
      ENDIF
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
      IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
        i3d = i3d + 1
        IGRIB(i3d) = NGRBO3
      ENDIF
    ENDIF
  ENDDO

  CALL ALLOCATE_SPEC(SPA7,NSMAX,NMSMAX,IDIM_SP7A3,IDIM_SP7A2,IGRIB)
  WRITE(NULOUT,*)'SPA7 ALLOCATED, NS3D=',SPA7%NS3D,', NS2D=',SPA7%NS2G
  SPA7=0.0_JPRB
  DEALLOCATE(IGRIB)
ELSE
  ALLOCATE(GP7A3(1,1,1,1))
!  CALL ALLOCATE_SPEC(SPA7,YRDIM%NSMAX,0,0,0,IGRIB)
!  ALLOCATE(SPA7%SP3D(1,1,1))
!  ALLOCATE(SPA7%SP2D(1,1))
!  ALLOCATE(SPA7%SP1D(1,2))
ENDIF
!     ------------------------------------------------------------------
GP7A3(:,:,:,:)=0.0_JPRB
!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',9I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUALLR
