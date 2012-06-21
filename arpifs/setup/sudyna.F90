!OCL  SCALAR
SUBROUTINE SUDYNA(KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0 , ONLY : LELAM    ,LRUBC    ,&
 & LPC_FULL ,LPC_NESC ,LPC_OLD ,LSLAG    ,LNHDYN  
USE YOMCT0B  , ONLY : LECMWF
USE YOMLUN , ONLY : NULNAM
USE YOMDYNA, ONLY : LGWADV   ,LRDBBC   ,NPDVAR   ,NVDVAR   ,&
 & ND4SYS   ,LSLHD  

#ifdef DOC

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
! End Modifications
!------------------------------------------------------------------

#endif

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
NVDVAR=3
ND4SYS=0
LSLHD=.FALSE.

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

  ! * ND4SYS>0 has a sense only in the NH model.
  ND4SYS=0
ENDIF

!*       2.3   Some tests

IERR=0

!* --- Tests on NPDVAR ---

IF ( NPDVAR /= 2 ) THEN
  ! * NPDVAR out of bounds?
  IERR=IERR+1
  WRITE(KULOUT,*) ' Variable NPDVAR must be 2!'
ENDIF

!* --- Tests on NVDVAR ---

IF ( NVDVAR < 3 .OR. NVDVAR > 4 ) THEN
  ! * NVDVAR out of bounds?
  IERR=IERR+1
  WRITE(KULOUT,*) ' Variable NVDVAR must be 3 or 4!'
ENDIF

IF( (NVDVAR==4).AND.LPC_OLD ) THEN
  ! * NVDVAR=4 used with LPC_OLD?
  IERR=IERR+1
  WRITE(KULOUT,*) ' LPC_OLD does not make sense with d4 (NVDVAR=4).'
ENDIF

!* --- Tests on ND4SYS ---

IF ( NVDVAR == 4 .AND. &
   & .NOT.(ND4SYS == 1 .OR. ND4SYS == 2 .OR. ND4SYS == 3 .OR. ND4SYS == 4) ) &
   & THEN  
  ! * ND4SYS not between 1 and 4 used with NVDVAR=4?
  ND4SYS=2
  WRITE(KULOUT,*) ' SUDYNA (warning!):', &
   & ' NVDVAR=4 and wrong value for ND4SYS => ND4SYS is set to 2'  
ENDIF

!* --- Tests on LGWADV ---

IF (LGWADV.AND.(.NOT.LELAM)) THEN
  ! * Use LGWADV with spherical geometry?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LGWADV=true is not coded for spherical geometry.'
ENDIF
IF (LGWADV.AND.(.NOT.LSLAG)) THEN
  ! * Use Eulerian scheme when LGWADV=true?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LGWADV=true is not coded in the Eulerian dynamics.'
ENDIF
IF (LGWADV.AND.LPC_FULL) THEN
  ! * Use "not yet coded" LPC_FULL=true when LGWADV=true?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LPC_FULL=true is not yet coded for LGWADV=true.'
ENDIF
IF (LGWADV.AND.LPC_NESC) THEN
  ! * Use "not yet coded" LPC_NESC=true when LGWADV=true?
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LPC_NESC=true is not yet coded for LGWADV=true.'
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

IF ( LGWADV .AND. .NOT.(NVDVAR == 0) ) THEN
  ! * Use of unavailable value of NVDVAR for option lgwadv=true?
  IERR=IERR+1
  WRITE(KULOUT,*) ' Option LGWADV=T can be currently used only for NVDVAR=0!'
ENDIF

!* --- Tests on LRDBBC ---
IF ( LRDBBC.AND.LGWADV ) THEN
  ! * Use of lrdbbc=true with lgwadv=true makes no sense!'
  IERR=IERR+1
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
  WRITE (KULOUT,*) ' SLHD acts only with SL advection.'
ENDIF

IF (LSLHD.AND.LECMWF) THEN
  ! * Use unavailable option LSLHD=T for ECMWF options for hor. diffusion?
  IERR=IERR+1
  WRITE (KULOUT,*) ' SLHD can be currently used for LECMWF=F only.'
ENDIF

IF (LSLHD.AND.LGWADV) THEN
  ! * Use unavailable option LSLHD=T for LGWADV=T?
  IERR=IERR+1
  WRITE (KULOUT,*) ' In NH model, SLHD can be currently used for LGWADV=F only'
ENDIF

IF (IERR >= 1) THEN
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SUDYNA: ABOR1 CALLED')
ENDIF

!*       2.4   Some warnings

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
WRITE(UNIT=KULOUT,FMT='('' ND4SYS = '',I2)') ND4SYS
WRITE(UNIT=KULOUT,FMT='('' LSLHD = '',L2)') LSLHD

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
IF (LHOOK) CALL DR_HOOK('SUDYNA',1,ZHOOK_HANDLE)
END SUBROUTINE SUDYNA
