SUBROUTINE svvarbc(pcvparam,knparam)
!-----------------------------------------------------------------------
!   SVVARBC - Save results of variational bias parameter estimation
!
!   Purpose.
!   --------
!   Update and save variational bias parameters after minimization
!
!   Interface.
!   ----------
!   CALL svvarbc(pcvparam,knparam)
!
!   Input arguments:
!      pcvparam  - parameter section of the control vector
!      knparam   - length of pcvparam
!
!   Implicit input:
!      yvarbc
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : yvarbc, nobgroup, nobparam

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: knparam 
REAL(KIND=JPRB)   ,INTENT(IN) :: pcvparam(knparam) 

INTEGER(KIND=JPIM) :: jg, ibeg, iend
REAL(KIND=JPRB)    :: zhook_handle

#include "abor1.intfb.h"
#include "cvarbcin.intfb.h"
#include "prvarbc.intfb.h"
#include "wrvarbc.intfb.h"

IF (lhook) CALL dr_hook('SVVARBC',0,zhook_handle)

IF (knparam/=nobparam) CALL ABOR1('SVVARBC: knparam/=nobparam')

! Put cv parameters into table
! ----------------------------
ibeg = 1
DO jg = 1, nobgroup
  iend = ibeg + yvarbc(jg)%nparam - 1
  yvarbc(jg)%params = pcvparam(ibeg:iend)
  ibeg = iend + 1
ENDDO

! Transform to physical space
! ---------------------------
CALL cvarbcin

! Update the estimates
! --------------------
DO jg = 1, nobgroup
  IF (yvarbc(jg)%ncount>0) THEN
      yvarbc(jg)%params = yvarbc(jg)%param5 + yvarbc(jg)%params  
  ELSE
      yvarbc(jg)%params = yvarbc(jg)%param5
  ENDIF
ENDDO

! Write to file
! -------------
CALL wrvarbc('VARBC.cycle',yvarbc,nobgroup,nobparam)

! Print the table
! ---------------
CALL prvarbc(1)

IF (lhook) CALL dr_hook('SVVARBC',1,zhook_handle)

END SUBROUTINE svvarbc
