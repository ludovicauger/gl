MODULE VARBC_table
!-----------------------------------------------------------------------
!   VARBC_table - Module for variational bias correction
!   Purpose. 
!   --------
!   Set up some basic parameters for variational bias correction
!   Author.
!   -------
!   Alan Geer 11-Jun-2009 - Needed to avoid circular dependencies between 
!                           varbc_pred and varbc_setup
!   Modifications.
!   --------------
!   Paul Poli 03-Mar-2011 - Added jpmxnqcparms max number of VARBC QC params.
!
!------------------------------------------------------------------------

USE parkind1, ONLY : JPIM

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC NOBGROUP, JPMXNGROUP, JPMXNQCPARMS,&
   &   CSTART_ZERO, CSTART_PRESCRIBED, CSTART_MODE

INTEGER(KIND=JPIM), PARAMETER :: jpmxngroup = 30000 ! max number of bias groups
                                                    ! changed from 10000
! Note from Paul Poli: it seems that jpmxngroup is also defined in yomvarbc!!!!
INTEGER(KIND=JPIM) :: nobgroup   ! total number of bias groups
INTEGER(KIND=JPIM), PARAMETER :: jpmxnqcparms = 2 ! max number of VARBC QC params

! Cold start behaviour
INTEGER(KIND=JPIM), PARAMETER :: CSTART_ZERO=0, CSTART_PRESCRIBED=1, CSTART_MODE=2

END MODULE VARBC_table
