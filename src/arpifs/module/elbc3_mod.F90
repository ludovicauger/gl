MODULE ELBC3_MOD

! Purpose :
! -------
!    Forcing a LAM model by another model:
!    Control variables for the LAM model, changed at level 3
!    - forcing by lateral boundary conditions
!    - pressure tendency coupling
!    - spectral nudging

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
!    K. YESSAD (CNRM/GMAP) after YEMCT0 and YEMCT3.

! Modifications :
! -------------
! Original : December 2010
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
!! USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
SAVE

!=============================================================================

!      1.    TYPE DEFINITION
!            ---------------

! none for the time being

!=============================================================================

!      2.    DECLARATIONS
!            ------------

! NETLS1 : Time step of the first set of lateral boundary  fields.
! NETLS2 : Time step of the second set of lateral boundary fields.
!          The current step NSTEP is between NETLS1 and NETLS2,
!          and NETLS2-NETLS1=NEFRCL.

! EWB1   : Weight for lateral boundary fields at time NETLS1
!          in the linear interpolation in time.
! EWB2   : Weight for lateral boundary fields at time NETLS2
!          in the linear interpolation in time.

! LESWLS : Logical to know if the time NETLS2 is at the beginning of
!          the  I/O work file or the buffer (.TRUE. in that case)
!          OR at the end of the I/O work file or buffer (.FALSE. in that case).
! NDD01  : Indication of proper part of buffers G..CPL for writing of LBC
!          in 0*NEFRCL and 1*NEFRCL

REAL(KIND=JPRB) :: EWB1
REAL(KIND=JPRB) :: EWB2
INTEGER(KIND=JPIM) :: NETLS1
INTEGER(KIND=JPIM) :: NETLS2
LOGICAL :: LESWLS
INTEGER(KIND=JPIM) :: NDD01

!=============================================================================

!! CONTAINS

!      3.    SET-UP

! none for the time being
! Calculations are currently done in:
! * ELSAC for NDD01
! * ELSAC, ELSRW and ELSIN0TA for LESWLS
! * ELSRW and ELSIN0TA for NETLS1, NETLS2, EWB1, EWB2
! ELSIN0TA is used in the TL and AD codes.
! ELSAC and ELSRW are used in the direct code.

!=============================================================================

END MODULE ELBC3_MOD
