#ifdef VPP
!OCL SCALAR
#endif
SUBROUTINE SUDYNA(KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0 , ONLY : LELAM    ,LRUBC    ,&
 & LPC_NESC ,LPC_OLD ,LSLAG    ,LNHDYN ,LTWOTL  
USE YOMCT0B  , ONLY : LECMWF
USE YOMLUN , ONLY : NULNAM
USE YOMDYNA, ONLY : LGWADV   ,LRDBBC   ,NPDVAR   ,NVDVAR   ,&
 & LSLHD    ,LSLHD_W  ,LSLHD_T  ,LSLHD_SPD,LSLHD_SVD,ND4SYS   ,&
 & LNHX     ,LNHXDER

!**** *SUDYNA*   - Initialize constants and control for the dynamics: part A

!     Purpose.
!     --------
!           Initialize YOMDYNA, a module that controls the
!           dynamics of the model. The variables initialized here are those
!           which are used in some other routines called under SU0YOMA and
!           the initialization of which cannot wait for the call of SUDYN under
!           SU0YOMB.

!           This routine will later collect the initialization of some
!           dynamical variables currently set-up in SUCT0.
!           The variables of YOMCT0/SUCT0/NAMCT0 which would be good candidates
!           to be moved towards YOMDYNA/SUDYNA/NAMDYNA in the future are:
!            LSLAG,LAPRXPK,LTWOTL,LSITRIC,LSPRT,LRUBC,LREGETA,
!            LVERTFE,LPC_OLD,LPC_NESC,LPC_FULL.
!           The moving of LRFRIC,LNHDYN,LVERCOR is also questionable. 

!**   Interface.
!     ----------
!        *CALL* *SUDYNA(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMDYNA

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     none

!     Called by SU0YOMA.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP)

! Modifications
! -------------
!   Original : September 2002
!   Modified 03-08-20 by F. Vana: option LSLHD
!   Modified August 2003: option LRDBBC.
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   05-Jun-2003 J. Masek   NH cleaning (NPDVAR, NVDVAR, LFULLIMP, LVSLWBC,
!                          LPC_NOTR)
!   15-Feb-2005 F. Vana : Split of the global LSLHD key.
!   20-Feb-2005 J. Vivoda  3TL Eul PC scheme, GWADV scheme for PC_FULL
!   14-Feb-2005 K. Yessad  Update the aborts.
!   N. Wedi and K. Yessad Nov-2007: ND4SYS=2 to stabilize NH model
! End Modifications
!------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KULOUT ! UNDETERMINED INTENT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IERR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "namdyna.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDYNA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

LGWADV=.FALSE.
LRDBBC=.FALSE.
NPDVAR=2
IF (LNHDYN) THEN
  NVDVAR=4
ELSE
  NVDVAR=3
ENDIF
LSLHD_W   =.FALSE.
LSLHD_T   =.FALSE.
LSLHD_SPD =.FALSE.
LSLHD_SVD =.FALSE.
! LSLHD defaults for GFLs are set in SUDIM1, before reading NAMGFL!!!

IF (LECMWF) THEN
  IF (LSLAG.AND.LNHDYN.AND.(NVDVAR == 4)) THEN
    ND4SYS=2
  ELSE
    ND4SYS=1
  ENDIF
ELSE
  ND4SYS=1
ENDIF

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

!        2.1   Read namelist.

CALL POSNAM(NULNAM,'NAMDYNA')
READ(NULNAM,NAMDYNA)

!*       2.2   Reset variables and test

IF(.NOT.LNHDYN) THEN

  ! * LGWADV=.TRUE. has a sense only in the NH model.
  LGWADV=.FALSE.

  ! * LRDBBC=.TRUE. has a sense only in the NH model.
  LRDBBC=.FALSE.

  ! * NPDVAR not used in hydrostatic model => set to safe default.
  NPDVAR=2

  ! * NVDVAR not used in hydrostatic model => set to safe default.
  NVDVAR=3

  ! * LSLHD_SPD = .T. and LSLHD_SVD = .T. has sense only in NH model.
  LSLHD_SPD = .FALSE.
  LSLHD_SVD = .FALSE.

  ! * Reset ND4SYS to 1
  ND4SYS=1
ENDIF

!*       2.3   Set up of the LSLHD (model internal) key

LSLHD=LSLHD_W .OR. LSLHD_T .OR. LSLHD_SPD .OR. LSLHD_SVD

! here we don't take into account LSLHD swithces for GFSs (to be read in SUDM1)

!*       2.4   Additional settings

LNHX=LNHDYN.AND.(NVDVAR==4).AND.(.NOT.(LGWADV.AND.ND4SYS==1))
! ky: ideally LNHXDER should be T only if the derivatives of NHX are used,
!     but having a different value for LNHX and LNHXDER seems to be problematic
!     for spectral transforms, so for the time being LNHXDER is set = LNHX.
!!neu LNHXDER=LNHDYN.AND.(NVDVAR==4).AND.(.NOT.(LGWADV))
LNHXDER=LNHX

!*       2.5   Some tests

IERR=0

!* --- Tests on NPDVAR ---

IF ( NPDVAR /= 2 ) THEN
  ! * NPDVAR out of bounds?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' Variable NPDVAR must be 2!'
ENDIF

!* --- Tests on NVDVAR ---

IF ( NVDVAR < 3 .OR. NVDVAR > 4 ) THEN
  ! * NVDVAR out of bounds?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' Variable NVDVAR must be 3 or 4!'
ENDIF

IF( (NVDVAR==4).AND.LPC_OLD ) THEN
  ! * NVDVAR=4 used with LPC_OLD?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LPC_OLD does not make sense with d4 (NVDVAR=4).'
ENDIF

!* --- Tests on LGWADV ---

IF (LGWADV.AND.(.NOT.LSLAG)) THEN
  ! * Use Eulerian scheme when LGWADV=true?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LGWADV=true is not coded in the Eulerian dynamics.'
ENDIF
IF (LGWADV.AND.LSLAG.AND.(.NOT.LTWOTL)) THEN
  ! * Use SL3TL scheme when LGWADV=true?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LGWADV=true is not coded in the SL3TL dynamics.'
  ! ky: in this case additional interpolations are required
  !     for the linear terms of "dver" equation, and they are
  !     not coded.
ENDIF
IF (LGWADV.AND.LSLAG.AND.LTWOTL.AND.(.NOT.LPC_NESC)) THEN
  ! * Use SL2TL scheme with LPC_NESC=F when LGWADV=true?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LGWADV=true is not coded for LPC_NESC=F in the SL2TL dyn.'
  ! ky: in this case additional interpolations are required
  !     for the linear terms of "dver" equation, and they are
  !     not coded.
ENDIF

IF(LGWADV .AND. LRUBC) THEN
  ! * these two options actually can run together on an informatic
  !   point of view, but the current assumptions done with LGWADV=T
  !   are that a particle which is on the top of the atmosphere remains
  !   on the top of the atmosphere;
  !   this is equivalent to assume that "etadot_top" is always zero.
  !   This condition is satisfied when LRUBC=F
  !   but not when LRUBC=T which gives a non-zero value to "etadot_top".
  !   So one forbids combination "LGWADV .AND. LRUBC" which leads
  !   to inconsistencies in the model at the top of the atmosphere.
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRUBC=true and LGWADV=true are inconsistent.'
ENDIF

!* --- Tests on LRDBBC ---
IF ( LRDBBC.AND.LGWADV ) THEN
  ! * Use of lrdbbc=true with lgwadv=true makes no sense!'
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' Options LGWADV=T and LRDBBC=T make no sense together!'
ENDIF
IF (LRDBBC.AND.(.NOT.LSLAG)) THEN
  ! * Use Eulerian scheme when LRDBBC=true?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRDBBC=true is the S.-L. discretization of BBC'
ENDIF

!* --- Tests on LSLHD ---

IF (LSLHD.AND.(.NOT.LSLAG)) THEN
  ! * Use unavailable option LSLHD=T with Eulerian scheme?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE (KULOUT,*) ' SLHD acts only with SL advection.'
ENDIF

IF (LSLHD.AND.LECMWF) THEN
  ! * Use unavailable option LSLHD=T for ECMWF options for hor. diffusion?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE (KULOUT,*) ' SLHD can be currently used for LECMWF=F only.'
  ! ky: in this case it is still missing the modification of the
  !     spectral diffusion (mainly in SUHDF) to be brought to reduce the
  !     intensity of the spectral diffusion.
ENDIF

IF (LSLHD_SVD.AND.LGWADV) THEN
  ! * Use unavailable option LSLHD_SVD=T for LGWADV=T?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE (KULOUT,*) &
   & ' In NH model, SLHD on vert. div. can be currently used for LGWADV=F only'
ENDIF

!* --- Tests on ND4SYS ---

IF (.NOT.(LSLAG.AND.LNHDYN.AND.(NVDVAR == 4)) .AND. (ND4SYS == 2)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) '(LSLAG.AND.LNHDYN.AND.(NVDVAR == 4))=F: use ND4SYS=1.'
ENDIF

WRITE(UNIT=KULOUT,FMT='('' ND4SYS = '',I1)') ND4SYS


IF (IERR >= 1) THEN
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SUDYNA: ABOR1 CALLED')
ENDIF

!*       2.6   Some warnings

!* --- Tests on LSLHD ---

IF (LSLHD.AND.(.NOT.LELAM)) THEN
  WRITE (KULOUT,*) ' SUDYNA: caution!:'
  WRITE (KULOUT,*) '         the setup of SLHD has not yet completely been'
  WRITE (KULOUT,*) '         updated for spherical geometry.'
ENDIF

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' YOMDYNA '')')
WRITE(UNIT=KULOUT,FMT='('' LGWADV = '',L2)') LGWADV
WRITE(UNIT=KULOUT,FMT='('' LRDBBC = '',L2)') LRDBBC
WRITE(UNIT=KULOUT,FMT='('' NPDVAR = '',I2)') NPDVAR
WRITE(UNIT=KULOUT,FMT='('' NVDVAR = '',I2)') NVDVAR
WRITE(UNIT=KULOUT,FMT='('' LSLHD_W   = '',L2)') LSLHD_W
WRITE(UNIT=KULOUT,FMT='('' LSLHD_T   = '',L2)') LSLHD_T
WRITE(UNIT=KULOUT,FMT='('' LSLHD_SPD = '',L2)') LSLHD_SPD
WRITE(UNIT=KULOUT,FMT='('' LSLHD_SVD = '',L2)') LSLHD_SVD
WRITE(UNIT=KULOUT,FMT='('' ==> LSLHD = '',L2)') LSLHD
WRITE(UNIT=KULOUT,FMT='('' ND4SYS = '',I1)') ND4SYS
WRITE(UNIT=KULOUT,FMT='('' LNHX = '',L2)') LNHX
WRITE(UNIT=KULOUT,FMT='('' LNHXDER = '',L2)') LNHXDER

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDYNA',1,ZHOOK_HANDLE)
END SUBROUTINE SUDYNA
