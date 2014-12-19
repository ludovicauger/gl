SUBROUTINE UPDATE_STATE (KONFIG, KIDIA, KFDIA, KLON, KLEV, LDMASK, &
! optional input
                      & PISTATE, &
                      & PA_u,PA_v,PA_T,PA_o3,PA_q,PA_a,PA_ql,PA_qi,PA_qr,PA_qs,&
                      & PTSTATE, &
! input/output
                      & POSTATE)

!===============================================================================
!**** *UPDATE_STATE* -  Routine for transfer, increment or update of  state fields
!                            used in physics
! 
!     KONFIG   - 1 update by tendency PT
!              - 2 simple transfer or incrementing by PA
!
!     PISTATE  - input state
!     PA_xx    - field to add 
!     PTSTATE  - tendencies from the state array
!     LDMASK   - mask of keys activating computation for a variable xx
!     POSTATE  - output state when PISTATE present, otherwise input/output state
!
!
!     F. Vana (ECMWF)
!
!     MODIFICATIONS.
!     -------------
!     Original 14-Sep-2012
!
! ---------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY2  , ONLY : YRPHY2
USE YOMPHYDER, ONLY : STATE_TYPE, MASK_GFL_TYPE
USE YOECLDP  , ONLY : NCLDQL, NCLDQR, NCLDQI, NCLDQS

! ---------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KONFIG
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
TYPE (MASK_GFL_TYPE), INTENT(IN) :: LDMASK
TYPE (STATE_TYPE),OPTIONAL ,INTENT(IN) :: PISTATE
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_u(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_v(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_T(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_o3(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_q(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_a(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_ql(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_qi(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_qr(KLON,KLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN) :: PA_qs(KLON,KLEV)
TYPE (STATE_TYPE),OPTIONAL ,INTENT(IN) :: PTSTATE
TYPE (STATE_TYPE),OPTIONAL   ,INTENT(INOUT) :: POSTATE

! ---------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ---------------------------------------------------------------------------------

#include "abor1.intfb.h"

! ---------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('UPDATE_STATE',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY)

! ---------------------------------------------------------------------------------


! Do the transfer if the Input-only array is present
IF (PRESENT(PISTATE)) THEN
  POSTATE%u(KIDIA:KFDIA,1:KLEV)=PISTATE%u(KIDIA:KFDIA,1:KLEV)
  POSTATE%v(KIDIA:KFDIA,1:KLEV)=PISTATE%v(KIDIA:KFDIA,1:KLEV)
  POSTATE%T(KIDIA:KFDIA,1:KLEV)=PISTATE%T(KIDIA:KFDIA,1:KLEV)
  IF (LDMASK%q) POSTATE%q(KIDIA:KFDIA,1:KLEV)=PISTATE%q(KIDIA:KFDIA,1:KLEV)
  IF (LDMASK%o3) POSTATE%o3(KIDIA:KFDIA,1:KLEV)=PISTATE%o3(KIDIA:KFDIA,1:KLEV)
  IF (LDMASK%a) POSTATE%a(KIDIA:KFDIA,1:KLEV)=PISTATE%a(KIDIA:KFDIA,1:KLEV)
  IF (LDMASK%ql) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQL)=PISTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQL)
  IF (LDMASK%qi) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQI)=PISTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQI)
  IF (LDMASK%qr) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQR)=PISTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQR)
  IF (LDMASK%qs) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQS)=PISTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQS)
ENDIF

! ---------------------------------------------------------------------------------

SELECT CASE (KONFIG)

! ---------------------------------------------------------------------------------

CASE (1)
  
  ! Do regular consistent update by a tendency

  IF (PRESENT(PTSTATE)) THEN

    ! Update of state by complete set of tendencies
    POSTATE%u(KIDIA:KFDIA,1:KLEV)=POSTATE%u(KIDIA:KFDIA,1:KLEV) &
      &  + TSPHY*PTSTATE%u(KIDIA:KFDIA,1:KLEV)
    POSTATE%v(KIDIA:KFDIA,1:KLEV)=POSTATE%v(KIDIA:KFDIA,1:KLEV) &
      &  + TSPHY*PTSTATE%v(KIDIA:KFDIA,1:KLEV)
    POSTATE%T(KIDIA:KFDIA,1:KLEV)=POSTATE%T(KIDIA:KFDIA,1:KLEV) &
      &  + TSPHY*PTSTATE%T(KIDIA:KFDIA,1:KLEV)
    IF (LDMASK%q) POSTATE%q(KIDIA:KFDIA,1:KLEV)=POSTATE%q(KIDIA:KFDIA,1:KLEV) &
      &  + TSPHY*PTSTATE%q(KIDIA:KFDIA,1:KLEV)
    IF (LDMASK%o3) POSTATE%o3(KIDIA:KFDIA,1:KLEV)=POSTATE%o3(KIDIA:KFDIA,1:KLEV) &
      &  + TSPHY*PTSTATE%o3(KIDIA:KFDIA,1:KLEV)
    IF (LDMASK%a) POSTATE%a(KIDIA:KFDIA,1:KLEV)=POSTATE%a(KIDIA:KFDIA,1:KLEV) &
      &  + TSPHY*PTSTATE%a(KIDIA:KFDIA,1:KLEV)
    IF (LDMASK%ql) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQL)=POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQL) &
      &  + TSPHY*PTSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQL)
    IF (LDMASK%qi) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQI)=POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQI) &
      &  + TSPHY*PTSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQI)
    IF (LDMASK%qr) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQR)=POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQR) &
      &  + TSPHY*PTSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQR)
    IF (LDMASK%qs) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQS)=POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQS) &
      &  + TSPHY*PTSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQS)

  ELSE

    CALL ABOR1('Updating state has to be done consistently for whole state.')
    ! Update of state by separete fields

  ENDIF


! -----------------------------------------------------------------------------

CASE (2)

  ! Incrementing separate fields, when required

  IF (PRESENT(PA_u)) POSTATE%u(KIDIA:KFDIA,1:KLEV)=POSTATE%u(KIDIA:KFDIA,1:KLEV) &
    &  + PA_u(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_v)) POSTATE%v(KIDIA:KFDIA,1:KLEV)=POSTATE%v(KIDIA:KFDIA,1:KLEV) &
    &  + PA_v(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_T)) POSTATE%T(KIDIA:KFDIA,1:KLEV)=POSTATE%T(KIDIA:KFDIA,1:KLEV) &
    &  + PA_T(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_q).AND.LDMASK%q) POSTATE%q(KIDIA:KFDIA,1:KLEV)= &
    & POSTATE%q(KIDIA:KFDIA,1:KLEV) + PA_q(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_o3).AND.LDMASK%o3) POSTATE%o3(KIDIA:KFDIA,1:KLEV)= &
    & POSTATE%o3(KIDIA:KFDIA,1:KLEV) + PA_o3(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_a).AND.LDMASK%a) POSTATE%a(KIDIA:KFDIA,1:KLEV)= &
    & POSTATE%a(KIDIA:KFDIA,1:KLEV) + PA_a(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_ql).AND.LDMASK%ql) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQL)= &
    & POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQL) + PA_ql(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_qi).AND.LDMASK%qi) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQI)= &
    & POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQI) + PA_qi(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_qr).AND.LDMASK%qr) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQR)= &
    & POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQR) + PA_qr(KIDIA:KFDIA,1:KLEV) 
  IF (PRESENT(PA_qs).AND.LDMASK%qs) POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQS)= &
    & POSTATE%cld(KIDIA:KFDIA,1:KLEV,NCLDQS) + PA_qs(KIDIA:KFDIA,1:KLEV) 


! -----------------------------------------------------------------------------
CASE DEFAULT
  CALL ABOR1('UPDATE_STATE: Unknown configuration  KONFIG')
END SELECT

! -----------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UPDATE_STATE',1,ZHOOK_HANDLE)
END SUBROUTINE UPDATE_STATE
