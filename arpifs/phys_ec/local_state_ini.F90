SUBROUTINE LOCAL_STATE_INI(KDIM, keymask, state_t0, state_tmp,  &
  & tendency_dyn, tendency_cml, tendency_tmp, tendency_vdf, tendency_loc, &
  & PSTATE_ARRG,PSTATE_ARRL, PSTATE_CLD, &
  & PU, PV, PT ,PGFL, PTENGMV, PTENGFL)

!**** *Initialization of derived variables for local state and tendencies in CALLPAR*

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------

! Derived arrays           Reserved space
! -----------------------------------------------
! KDIM     : Derived variable for dimensions
! keymask
! state_t0, tendency_dyn   PSTATE_ARRG
! state_tmp, tendency_cml, tendency_tmp, tendency_vdf, tendency_loc
!                          PSTATE_ARRL
!                          PSTATE_CLD

! Global derived variables for initialization
! PU, PV, PT  - GMV
! PGFL        - GFL
! PTEN[U,V,T] - GMV tendencies
! PTENGFL - tendency of GFL (GFL time T1)


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-12-05  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER, ONLY : DIMENSION_TYPE, MASK_GFL_TYPE, STATE_TYPE
USE YOMGMV   , ONLY : YRGMV
USE YOM_YGFL , ONLY : YGFL
USE YOECLDP  , ONLY : YRECLDP, NCLDQR, NCLDQS, NCLV, NCLDQI, NCLDQL
!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE),INTENT (IN)   :: KDIM
TYPE (MASK_GFL_TYPE) ,INTENT (OUT)   :: keymask
TYPE (STATE_TYPE)    ,INTENT(OUT)  :: state_t0 , tendency_dyn, tendency_cml
TYPE (STATE_TYPE)    ,INTENT(OUT)  :: state_tmp, tendency_tmp, tendency_vdf, tendency_loc
REAL(KIND=JPRB)      ,INTENT(INOUT), POINTER :: PSTATE_ARRG(:,:,:)
REAL(KIND=JPRB)      ,INTENT(INOUT), POINTER :: PSTATE_ARRL(:,:,:)
REAL(KIND=JPRB)      ,INTENT(INOUT), POINTER :: PSTATE_CLD(:,:,:,:)
REAL(KIND=JPRB)      ,INTENT(IN),    TARGET  :: PU(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)      ,INTENT(IN),    TARGET  :: PV(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)      ,INTENT(IN),    TARGET  :: PT(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)      ,INTENT(IN),    TARGET  :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
REAL(KIND=JPRB)      ,INTENT(IN),    TARGET  :: PTENGMV(KDIM%KLON,KDIM%KLEV,YRGMV%YT1%NDIM)
REAL(KIND=JPRB)      ,INTENT(IN),    TARGET  :: PTENGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM1)
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ICOUNT, IDIM0, IDIM1

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LOCAL_STATE_INI',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, YA=>YGFL%YA, YI=>YGFL%YI, &
 & YL=>YGFL%YL, YO3=>YGFL%YO3, YQ=>YGFL%YQ, YR=>YGFL%YR, YS=>YGFL%YS, &
 & YT1=>YRGMV%YT1)

!-----------------------------------------------------------------------

! KEYMASK (mask out passive GFL arrays)

keymask%q  => YQ%LACTIVE
keymask%o3 => YO3%LACTIVE
keymask%a  => YA%LACTIVE
keymask%ql => YL%LACTIVE
keymask%qi => YI%LACTIVE
keymask%qr => YR%LACTIVE
keymask%qs => YS%LACTIVE



! -----------------------------------------
!*  STATES communicating with global arrays
!    (state_t0, tendency_dyn)
! -----------------------------------------

! Get size and allocate the space
IDIM1=2  ! we have 2 arrays like that
IDIM0=0  ! GMV are always present
if (.not. keymask%q)  IDIM0=IDIM0+1
if (.not. keymask%o3) IDIM0=IDIM0+1 
if (.not. keymask%a)  IDIM0=IDIM0+1 
IDIM0=IDIM0*IDIM1
if ( IDIM0 > 0 ) ALLOCATE( PSTATE_ARRG(KDIM%KLON,KDIM%KLEV,IDIM0) )

!  Association of pointers

! 1. state_t0
state_t0%u   => PU
state_t0%v   => PV
state_t0%T   => PT
ICOUNT=0
IF (keymask%q) THEN
  state_t0%q     => PGFL(:,:,YQ%MP9_PH)
ELSE
  ICOUNT=ICOUNT+1
  state_t0%q     => PSTATE_ARRG(:,:,ICOUNT)
ENDIF
IF (keymask%a) THEN
  state_t0%a     => PGFL(:,:,YA%MP9_PH)
ELSE
  ICOUNT=ICOUNT+1
  state_t0%a     => PSTATE_ARRG(:,:,ICOUNT)
ENDIF
IF (keymask%o3) THEN
  state_t0%o3    => PGFL(:,:,YO3%MP9_PH)
ELSE
  ICOUNT=ICOUNT+1
  state_t0%o3    => PSTATE_ARRG(:,:,ICOUNT)
ENDIF

! 2. tendency_dyn 
tendency_dyn%u   => PTENGMV(:,:,YT1%MU)
tendency_dyn%v   => PTENGMV(:,:,YT1%MV)
tendency_dyn%T   => PTENGMV(:,:,YT1%MT)
IF (keymask%q) THEN
  tendency_dyn%q => PTENGFL(:,:,YQ%MP1)
ELSE
  ICOUNT=ICOUNT+1
  tendency_dyn%q => PSTATE_ARRG(:,:,ICOUNT)
ENDIF
IF (keymask%a) THEN
  tendency_dyn%a => PTENGFL(:,:,YA%MP1)
ELSE
  ICOUNT=ICOUNT+1
  tendency_dyn%a => PSTATE_ARRG(:,:,ICOUNT)
ENDIF
IF (keymask%o3) THEN
  tendency_dyn%o3 => PTENGFL(:,:,YO3%MP1)
ELSE
  ICOUNT=ICOUNT+1
  tendency_dyn%o3 => PSTATE_ARRG(:,:,ICOUNT)
ENDIF
! Security
IF (ICOUNT > IDIM0) CALL ABOR1('NUMBER OF ARRAYS IN PSTATE_ARRG EXCEEDS ITS ALLOCATED SPACE')

! Initialization
if ( IDIM0 > 0 ) PSTATE_ARRG(:,:,:) = 0.0_JPRB


! -----------------------------------------
!*  Purely local STATES 
!    (tendency_cml, state_tmp, tendency_tmp, tendency_vdf, tendency_loc)
! -----------------------------------------

! Get size and allocate the space
IDIM1=5  ! we have 5 arrays like that
IDIM0=6  ! 3 * GMV + 3 * GFL 
IDIM0=IDIM0*IDIM1
ALLOCATE( PSTATE_ARRL(KDIM%KLON,KDIM%KLEV,IDIM0) )

! Associate pointers
! 1. tendency_cml
ICOUNT=1
tendency_cml%u => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_cml%v => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_cml%T => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_cml%q => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_cml%a => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_cml%o3=> PSTATE_ARRL(:,:,ICOUNT)

! 2. state_tmp
ICOUNT=ICOUNT+1
state_tmp%u => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
state_tmp%v => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
state_tmp%T => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
state_tmp%q => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
state_tmp%a => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
state_tmp%o3=> PSTATE_ARRL(:,:,ICOUNT)

! 3. tendency_tmp
ICOUNT=ICOUNT+1
tendency_tmp%u => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_tmp%v => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_tmp%T => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_tmp%q => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_tmp%a => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_tmp%o3=> PSTATE_ARRL(:,:,ICOUNT)

! 4. tendency_vdf
ICOUNT=ICOUNT+1
tendency_vdf%u => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_vdf%v => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_vdf%T => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_vdf%q => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_vdf%a => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_vdf%o3=> PSTATE_ARRL(:,:,ICOUNT)

! 5. tendency_loc
ICOUNT=ICOUNT+1
tendency_loc%u => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_loc%v => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_loc%T => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_loc%q => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_loc%a => PSTATE_ARRL(:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_loc%o3=> PSTATE_ARRL(:,:,ICOUNT)

! Security
IF (ICOUNT > IDIM0) CALL ABOR1('NUMBER OF ARRAYS IN PSTATE_ARRL EXCEEDS ITS ALLOCATED SPACE')

! Initialization
!DIR$ PREFERVECTOR
!DIR$ NOPATTERN
PSTATE_ARRL(:,:,:) = 0.0_JPRB

! -----------------------------------------
!*  CLOUD variables for all the states 
! -----------------------------------------

! Get size and allocate the space
IDIM0=7  ! we have 7 arrays like that 
ALLOCATE( PSTATE_CLD(KDIM%KLON,KDIM%KLEV,NCLV,IDIM0) )

!  Association of pointers
ICOUNT=1
state_t0%cld     => PSTATE_CLD(:,:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_dyn%cld => PSTATE_CLD(:,:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_cml%cld => PSTATE_CLD(:,:,:,ICOUNT)
ICOUNT=ICOUNT+1
state_tmp%cld    => PSTATE_CLD(:,:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_tmp%cld => PSTATE_CLD(:,:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_vdf%cld => PSTATE_CLD(:,:,:,ICOUNT)
ICOUNT=ICOUNT+1
tendency_loc%cld => PSTATE_CLD(:,:,:,ICOUNT)

! Initialization
PSTATE_CLD(:,:,:,:)= 0.0_JPRB

! copying of glogal files where desirable
IF (keymask%ql) THEN
  state_t0%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQL)    =PGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YL%MP9_PH)
ENDIF
IF (keymask%qi) THEN
  state_t0%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQI)    =PGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YI%MP9_PH)
ENDIF
IF (keymask%qr) THEN
  state_t0%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQR)    =PGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YR%MP9_PH)
ENDIF
IF (keymask%qs) THEN
  state_t0%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQS)    =PGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YS%MP9_PH)
ENDIF

IF (keymask%ql) THEN
  tendency_dyn%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQL) = PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YL%MP1)
ENDIF
IF (keymask%qi) THEN
  tendency_dyn%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQI) = PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YI%MP1)
ENDIF
IF (keymask%qr) THEN
  tendency_dyn%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQR) = PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YR%MP1)
ENDIF
IF (keymask%qs) THEN
  tendency_dyn%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQS) = PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YS%MP1)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LOCAL_STATE_INI',1,ZHOOK_HANDLE)
END SUBROUTINE LOCAL_STATE_INI
