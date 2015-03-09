!OCL  NOEVAL
MODULE SPNG_MOD

! Purpose :
! -------
!    Module for sponge applied at the top of the models.
!    This new sponge scheme can be used in 3D models.
!    - sponge is done in spectral space for GMV and spectral GFL.
!    - sponge is done in grid-point space for grid-point GFL.
!    Replaces the old sponge under NSPONGE=2

! Interface :
! ---------
!    Empty.

! External :  
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------

! Author :
! ------
!    K. YESSAD (CNRM/GMAP), after old sponge
!    Original : October 2011

! Modifications :
! -------------
!    T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!    K. Yessad (July 2014): Move some variables.
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LTWOTL
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YOMDIMV  , ONLY : YRDIMV
USE YOMSTA   , ONLY : YRSTA
USE YOMRIP   , ONLY : YRRIP

IMPLICIT NONE
SAVE

!=============================================================================

!      1.    TYPE DEFINITIONS
!            ----------------

! none for the time being.

!=============================================================================

!      2.    DECLARATIONS
!            ------------

! Namelist variables:
! * LNSPONGE : to switch on new sponge:
! * RSPONBT  : altitude of the bottom of the sponge layer.
! * RSPONTP  : altitude of the top of the sponge layer.
! * RSPONTAU : time scale of absorption.
! * RSPONGN  : minimum value for RSPONGF.
! Other variables:
! * RSPONGF  : sponge function at full levels.
! Remarks:
! * for RSPONBT,RSPONTP,RSPONTAU,RSPONGN,RSPONGF: index 1 for GMV, 2 for sp. GFL, 3 for gp. GFL.

LOGICAL :: LNSPONGE
REAL(KIND=JPRB) :: RSPONBT(3)
REAL(KIND=JPRB) :: RSPONTP(3)
REAL(KIND=JPRB) :: RSPONTAU(3)
REAL(KIND=JPRB) :: RSPONGN(3)
REAL(KIND=JPRB), ALLOCATABLE :: RSPONGF(:,:)

NAMELIST /NAMSPNG/ LNSPONGE,RSPONBT,RSPONTP,RSPONTAU,RSPONGN

#include "posnam.intfb.h"

!=============================================================================

CONTAINS

!      3.    ENCAPSULATED ROUTINES (SETUP, ALLOC, DEALLOC)
!            ---------------------------------------------

SUBROUTINE SUSPNG

!--------------------------------------------------------------------------
! Sets-up new sponge variables
!--------------------------------------------------------------------------

CHARACTER(LEN = 80) :: CLFMT
INTEGER(KIND=JPIM) :: JLEV,JJ
REAL(KIND=JPRB) :: ZARG, ZTSTEP, ZTSTEP_REF, ZEXPO, ZRSPONGN
REAL(KIND=JPRB) :: ZALTF(YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPNG_MOD:SUSPNG',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & TSTEP=>YRRIP%TSTEP, &
 & STZ=>YRSTA%STZ)
!--------------------------------------------------------------------------

!      3.1   Set default values:

IF ( LTWOTL ) THEN
  ZTSTEP = TSTEP
ELSE
  ZTSTEP = 2.0_JPRB*TSTEP
ENDIF

! ZTSTEP_REF and ZEXPO can go later in namelist;
!  they allow to control sponge for "evanescent timesteps".
! ZTSTEP << ZTSTEP_REF => no sponge (ZRSPONGN=1).
! ZTSTEP >> ZTSTEP_REF => ZRSPONGN=RSPONGN
ZTSTEP_REF=1.0_JPRB
ZEXPO=2.0_JPRB

LNSPONGE=.FALSE.

RSPONBT(1) = 10000.0_JPRB
RSPONBT(2) = 10000.0_JPRB
RSPONBT(3) = 10000.0_JPRB
RSPONTP(1) = 20000.0_JPRB
RSPONTP(2) = 20000.0_JPRB
RSPONTP(3) = 20000.0_JPRB
RSPONTAU(1)= 5.0_JPRB*ZTSTEP
RSPONTAU(2)= 5.0_JPRB*ZTSTEP
RSPONTAU(3)= 5.0_JPRB*ZTSTEP
RSPONGN(1) = 0.0_JPRB
RSPONGN(2) = 0.0_JPRB
RSPONGN(3) = 0.0_JPRB

!      3.2   Read namelist:

CALL POSNAM(NULNAM,'NAMSPNG')
READ(NULNAM,NAMSPNG)

!      3.3   Write namelist variables:

WRITE(NULOUT, '(A)') '----- SPNG_MOD PRINTINGS:'
WRITE(NULOUT, '(A, L2)'   ) 'LNSPONGE  = ', LNSPONGE

IF (LNSPONGE) THEN
  WRITE(NULOUT, '(A)') 'NEW SPONGE IS ON'
  WRITE(NULOUT, '(A, F10.2)') 'RSPONTAU for GMV     = ', RSPONTAU(1)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONTAU for sp. GFL = ', RSPONTAU(2)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONTAU for gp. GFL = ', RSPONTAU(3)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONTP  for GMV     = ', RSPONTP(1)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONTP  for sp. GFL = ', RSPONTP(2)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONTP  for gp. GFL = ', RSPONTP(3)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONBT  for GMV     = ', RSPONBT(1)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONBT  for sp. GFL = ', RSPONBT(2)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONBT  for gp. GFL = ', RSPONBT(3)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONGN  for GMV     = ', RSPONGN(1)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONGN  for sp. GFL = ', RSPONGN(2)
  WRITE(NULOUT, '(A, F10.2)') 'RSPONGN  for gp. GFL = ', RSPONGN(3)
  WRITE(NULOUT, '(A)') ' '
ENDIF

!      3.4   Allocate and compute RSPONGF:

IF (LNSPONGE) THEN

  ALLOCATE(RSPONGF(NFLEVG,3))
  CLFMT = '(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)'
  WRITE(NULOUT, CLFMT) 'RSPONGF', SIZE(RSPONGF), SHAPE(RSPONGF)

  ZALTF(1:NFLEVG)=STZ(1:NFLEVG)
  DO JJ=1,3
    ZRSPONGN=1.0_JPRB-TANH((ZTSTEP/ZTSTEP_REF)**ZEXPO)*(1.0_JPRB-RSPONGN(JJ))
    IF (ABS(RSPONTP(JJ)-RSPONBT(JJ)) > 1.E-10) THEN
      ! RSPONTP>RSPONBT (ZALTF may be between RSPONBT and RSPONTP).
      DO JLEV=1,NFLEVG
        IF ( ZALTF(JLEV) >= RSPONTP(JJ) ) THEN
          RSPONGF(JLEV,JJ)=ZRSPONGN
        ELSEIF ( ZALTF(JLEV) <= RSPONBT(JJ) ) THEN
          RSPONGF(JLEV,JJ)=1.0_JPRB
        ELSE
          ZARG=RPI*(RSPONTP(JJ)-ZALTF(JLEV))/(2.0_JPRB*(RSPONTP(JJ)-RSPONBT(JJ)))
          RSPONGF(JLEV,JJ)=ZRSPONGN &
           & +(1.0_JPRB-ZRSPONGN)*RSPONTAU(JJ)*TAN(ZARG)/(ZTSTEP+RSPONTAU(JJ)*TAN(ZARG))
        ENDIF
      ENDDO
    ELSE
      ! RSPONTP=RSPONBT.
      DO JLEV=1,NFLEVG
        IF ( ZALTF(JLEV) >= RSPONTP(JJ) ) THEN
          RSPONGF(JLEV,JJ)=ZRSPONGN
        ELSE
          RSPONGF(JLEV,JJ)=1.0_JPRB
        ENDIF
      ENDDO
    ENDIF
  ENDDO

  WRITE(NULOUT, '(A)') ' '
  WRITE(NULOUT, '(A)') 'ABSORBANT COEFFICIENT ON FULL LEVELS:'
  WRITE(NULOUT, '(A4,1X,A9,1X,A9,1X,A9,1X,A9,1X,A9,1X,A9,1X,A9)') ' LEV',' ALTI (m)', &
   & '1-RSPONGF',' RSPONGF ','1-RSPONGF',' RSPONGF ','1-RSPONGF',' RSPONGF '
  WRITE(NULOUT, '(A4,1X,A9,1X,A9,1X,A9,1X,A9,1X,A9,1X,A9,1X,A9)') '    ','         ', &
   & ' for GMV ',' for GMV ','for spGFL','for spGFL','for gpGFL','for gpGFL'
  DO JLEV=1,NFLEVG
    WRITE(NULOUT, '(I4,1X,F9.2,1X,F9.6,1X,F9.6,1X,F9.6,1X,F9.6,1X,F9.6,1X,F9.6)') &
     & JLEV,ZALTF(JLEV), &
     & 1.0_JPRB-RSPONGF(JLEV,1),RSPONGF(JLEV,1), &
     & 1.0_JPRB-RSPONGF(JLEV,2),RSPONGF(JLEV,2), &
     & 1.0_JPRB-RSPONGF(JLEV,3),RSPONGF(JLEV,3)
  ENDDO
  WRITE(NULOUT, *)

ENDIF

!--------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPNG_MOD:SUSPNG',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPNG

!--------------------------------------------------------------------------

SUBROUTINE DEALLO_SPNG
!--------------------------------------------------------------------------
! Deallocates new sponge variables
!--------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPNG_MOD:DEALLO_SPNG',0,ZHOOK_HANDLE)

IF (ALLOCATED(RSPONGF)) DEALLOCATE(RSPONGF)

IF (LHOOK) CALL DR_HOOK('SPNG_MOD:DEALLO_SPNG',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_SPNG

!--------------------------------------------------------------------------
END MODULE SPNG_MOD
