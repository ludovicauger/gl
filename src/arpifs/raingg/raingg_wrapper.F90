SUBROUTINE RAINGG_WRAPPER (ROBHDR,ROBODY,SATHDR,SATBODY, & 
                         & YDGP5, YDGP_TL, YDGP_AD, LDSCREEN, KSET)    
              
! Interface between hop/tl/ad and the raingg/ad/tl routines, necessary now that
! raingg is called in the observation operator and not directly in the
! physics. This function serves direct, TL and AD purposes, with the presence or
! absence of optional arguments determining the behaviour.
!
! Physics variables are passed in using pointers to the original arrays
! (e.g. the arguments of this routine). In particular, this means that adjoint 
! perturbations are "passed out" of the routine by updating the original variable
! directly. All other I/O for this operator (e.g. precip, screening flags, observation 
! error, bias correction) goes via the ODB, using the functions raingg_put, 
! raingg_get etc.
   
! RAINGG_WRAPPER is called from OBSOP_PRECIP_ACCUM.

! P. Lopez  May 2017  Moving RAINGG obs from model to obs part of the IFS.
       
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK

USE GOM_PLUS, ONLY : TYPE_GOM_PLUS
USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW
USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW),    INTENT(INOUT) :: ROBHDR,ROBODY,SATHDR,SATBODY 
TYPE(TYPE_GOM_PLUS), INTENT(IN)    :: YDGP5 ! model variables at observation locations
TYPE(TYPE_GOM_PLUS), INTENT(IN),    OPTIONAL :: YDGP_TL   ! model variables - TL 
TYPE(TYPE_GOM_PLUS), INTENT(INOUT), OPTIONAL :: YDGP_AD   ! model variables - AD
LOGICAL,             INTENT(IN),    OPTIONAL :: LDSCREEN  ! Do one-off screening and other preparations 
INTEGER (KIND=JPIM), INTENT(IN),    OPTIONAL :: KSET      ! Contains obs info that might be useful.

LOGICAL :: LLSCREEN, LLTL, LLAD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: JOBS

#include "raingg_screen.intfb.h"
#include "raingg_obsop.intfb.h"
#include "raingg_obsop_tl.intfb.h"
#include "raingg_obsop_ad.intfb.h"

!---------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK ('RAINGG_WRAPPER',0,ZHOOK_HANDLE)

! Decide if alternative behaviour required: TL or AD or screening.
LLTL=.FALSE.
IF (PRESENT(YDGP_TL)) LLTL=.TRUE. 
LLAD=.FALSE.
IF (PRESENT(YDGP_AD)) LLAD=.TRUE. 
LLSCREEN=.FALSE.
IF (PRESENT(LDSCREEN)) LLSCREEN = LDSCREEN


! Call observation operators.
IF ( (.NOT. LLTL) .AND. (.NOT. LLAD) ) THEN

  IF (LLSCREEN) CALL RAINGG_SCREEN (ROBHDR, ROBODY, SATHDR, SATBODY, & 
                                 & YDGP5%NDLEN, YDGP5%NFLEVG, YDGP5)

  ! Basic forward operator for updates.
  CALL RAINGG_OBSOP  (ROBHDR, ROBODY, SATHDR, SATBODY, YDGP5%NDLEN, &
                   & YDGP5%NFLEVG, YDGP5)

ELSEIF (LLTL) THEN

  ! Tangent linear.
  CALL RAINGG_OBSOP_TL (ROBHDR, ROBODY, SATHDR, SATBODY, YDGP5%NDLEN, &
                     & YDGP5%NFLEVG, YDGP5, YDGP_TL)     

ELSEIF (LLAD) THEN

  ! Adjoint. 
  CALL RAINGG_OBSOP_AD (ROBHDR, ROBODY, SATHDR, SATBODY, YDGP5%NDLEN, &
                     & YDGP5%NFLEVG, YDGP5, YDGP_AD)

ENDIF

IF (LHOOK) CALL DR_HOOK ('RAINGG_WRAPPER',1,ZHOOK_HANDLE)

END SUBROUTINE RAINGG_WRAPPER
