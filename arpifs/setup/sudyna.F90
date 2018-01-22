#ifdef VPP
!OCL SCALAR
#endif
SUBROUTINE SUDYNA(KULOUT)

!**** *SUDYNA*   - Initialize constants and control for the dynamics: part A

!     Purpose.
!     --------
!           Initialize YOMDYNA, a module that controls the
!           dynamics of the model. The variables initialized here are those
!           which are used in some other routines called under SU0YOMA and
!           the initialization of which cannot wait for the call of SUDYN under
!           SU0YOMB.

!           This routine will later collect the initialization of some
!           dynamical variables currently set-up in SUCT0 and SUDYN:
!           most of variables which do not depend on model geometry.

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
!        Original : September 2002

! Modifications
! -------------
!   N. Wedi and K. Yessad Nov-2007: ND4SYS=2 to stabilize NH model
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   30-Jun-2008 J. Masek   New SLHD interpolators.
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Dec 2009): LRWSDLW,LRWSDLR,LRWSDLG=T,T,T in NH model for LGWADV=F.
!   F. Vana  22-Feb-2011: option L3DTURB
!   K. Yessad (Nov 2011): introduce LRALTVDISP,LRPRSLTRJ,LCURVW,LRFRICISOTR
!   N. Wedi (Nov 2011): LGRADSP
!   K. Yessad (Sep 2013): final value of LSLHD, and LSLHDQUAD set-up there.
!   P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!   S. Malardel (Nov 2013): setup COMAD switches and tests
!   K. Yessad (July 2014): Various setup and module refactoring.
!   F. Vana 13-Feb-2014  LSLHDVER
!   K. Yessad (Dec 2016): Prune obsolete options.
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LSLAG, LNHDYN, LTWOTL, LRPLANE, LELAM, LECMWF, LR2D, NCONF
USE YOMCVER  , ONLY : PRT_CVER, SUCVER, LVERTFE
USE YOM_GRIB_CODES  , ONLY : NGRBQ, NGRBVO, NGRBD, NGRBT, NGRBLNSP, NGRBALPHA
USE YOMLUN   , ONLY : NULNAM
USE YOMDYNA  , ONLY : LGWADV, LRDBBC, NPDVAR, NVDVAR, &
 &                    LSLHD, LSLHD_W, LSLHD_T, LSLHD_SPD, LSLHD_SVD, LSLHD_GFL, LSLHD_OLD, &
 &                    LSLHD_STATIC, LSLHDQUAD, SLHDKMIN, SLHDKMAX, SLHDKREF,SLHDEPSH, SLHDEPSV, LSLHDVER, &
 &                    ND4SYS, LNHX, LNHXDER, LNH_PDVD, &
 &                    LVERCOR, LRWSDLW, LRWSDLR, LRWSDLR2, LRWSDLG, NGWADVSI, LSLDIA, L3DTURB, &
 &                    LRALTVDISP,LRPRSLTRJ,LCURVW, &!!LRFRIC,LRFRICISOTR, &
 &                    LVSPLIP,LAPRXPK,NDLNPR,RHYDR0,NITPRHS,RC_PD1,LGRADSP,LGRADGP,LRUBC, &
 &                    LCOMAD,LCOMADH,LCOMADV,&
 &                    LCOMAD_W,LCOMAD_T,LCOMAD_SPD,LCOMAD_SVD,LCOMAD_SP,LCOMAD_GFL,&
 &                    LPC_FULL, LPC_CHEAP, LNESC, LNESCT, LNESCV, LSETTLST, LSETTLSV, LSETTLS, LELTRA, &
 &                    LSLINL, LSLINLC2,LDRY_ECMWF
USE YOMACV   , ONLY : LJB_ACV, NACV, RACVS, MGRBACV, MHYBRIDVAR

!------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)    :: KULOUT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IERR, IACV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sudyncore.intfb.h"
#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "namdyna.nam.h"

NAMELIST/NAMACV/ LJB_ACV, NACV, RACVS

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDYNA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

LVSPLIP=.FALSE. ! Provisional value, may be modified via NAMGFL.

LGWADV=.FALSE.
NGWADVSI=1
NPDVAR=2
IF (LNHDYN) THEN
  NVDVAR=4
  LRDBBC=LSLAG
ELSE
  NVDVAR=3
  LRDBBC=.FALSE.
ENDIF
LSLHD_W   =.FALSE.
LSLHD_T   =.FALSE.
LSLHD_SPD =.FALSE.
LSLHD_SVD =.FALSE.
LSLHD_GFL =.FALSE.
LSLHD_OLD =.TRUE.
LSLHD_STATIC=.FALSE.
SLHDKMIN=0.0_JPRB
SLHDKMAX=1.0_JPRB
SLHDKREF=-1.0_JPRB
SLHDEPSH=0.0_JPRB
SLHDEPSV=0.0_JPRB
! LSLHD defaults for GFLs are set in SUDEFO_GFLATTR, before reading NAMGFL!!!
LCOMAD    =.FALSE.
LCOMADH   =.FALSE.
LCOMADV   =.FALSE.
LCOMAD_W  =.FALSE.
LCOMAD_T  =.FALSE.
LCOMAD_SPD=.FALSE.
LCOMAD_SVD=.FALSE.
LCOMAD_SP =.FALSE.
LCOMAD_GFL =.FALSE.
LSLHDVER=LECMWF

LGRADSP=.FALSE.
LGRADGP=.FALSE.
IF (LECMWF) THEN
  IF (LSLAG) THEN
    LGRADSP=.TRUE.
  ENDIF
ENDIF
IF (LSLAG.AND.LNHDYN.AND.(NVDVAR == 4)) THEN
  ND4SYS=2
ELSE
  ND4SYS=1
ENDIF

LVERCOR=.FALSE.
LRWSDLW=.FALSE.
LRWSDLR=.FALSE.
LRWSDLR2=.FALSE.
LRWSDLG=.FALSE.
NITPRHS=8
RC_PD1=1.0_JPRB

LSLDIA=.FALSE.

L3DTURB=.FALSE.

IF (LECMWF) THEN
  LAPRXPK=.TRUE.
  RHYDR0=LOG(2._JPRB)
ELSE
  LAPRXPK=.FALSE.
  RHYDR0=1._JPRB
ENDIF
NDLNPR=0

LRUBC=.FALSE.

LRALTVDISP=.FALSE.
IF (LECMWF) THEN
  LRPRSLTRJ=.TRUE.
ELSE
  LRPRSLTRJ=(NPRINTLEV > 0)
ENDIF
LCURVW=.FALSE.
!!IF (LECMWF) THEN
!!  LRFRIC=.TRUE.
!!ELSE
!!  LRFRIC=.FALSE.
!!ENDIF
!!LRFRICISOTR=.FALSE.

LPC_FULL=.FALSE.
LPC_CHEAP=.FALSE.

LNESCT=.FALSE.
LNESCV=.FALSE.
LNESC=.FALSE.

LELTRA=.FALSE.
LSETTLST=LTWOTL
LSETTLSV=LTWOTL
LSETTLS=LTWOTL
IF (LECMWF) THEN
  LDRY_ECMWF=.TRUE.
ELSE
  LDRY_ECMWF=.FALSE.
ENDIF

LJB_ACV = .FALSE. 
NACV = 1_JPIM
RACVS = 1._JPRB

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

!        2.1   Read namelist.

CALL POSNAM(NULNAM,'NAMDYNA')
READ(NULNAM,NAMDYNA)

CALL POSNAM(NULNAM,'NAMACV')
READ(NULNAM,NAMACV)

!*       2.2   Reset variables and test.

! * If relevant, is the NH model a pressure departure + vertical
!   divergence one or a Phi-gw one?
IERR=0
IF (LNHDYN) THEN
  IF (NPDVAR == 2 .AND. (NVDVAR==3 .OR. NVDVAR==4)) THEN
    ! this is a pressure departure and vertical divergence one.
    LNH_PDVD=.TRUE.
  ELSE
    ! such configuration does not exist.
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,*) ' Not existing configuration for (NPDVAR,NVDVAR)!'
  ENDIF
ELSE
  ! hydrostatic model.
  ! and in this case,
  !  * LNH_PDVD is always F.
  !  * (LGWADV,NGWADVSI,LRDBBC,ND4SYS) is always (F,1,F,1).
  !  * (NPDVAR,NVDVAR) is always (2,3) for safety.
  !  * (LSLHD_SPD,LSLHD_SVD) is always (F,F).
  LNH_PDVD=.FALSE.
  LGWADV=.FALSE.
  NGWADVSI=1
  LRDBBC=.FALSE.
  NPDVAR=2
  NVDVAR=3
  LSLHD_SPD = .FALSE.
  LSLHD_SVD = .FALSE.
  ND4SYS=1
ENDIF
! * Switch off 'LVERCOR' deep layer model key when not relevant.
IF (LVERCOR.AND.LR2D) LVERCOR=.FALSE.
IF (LVERCOR.AND.(NCONF /= 1.AND.NCONF /= 302)) LVERCOR=.FALSE.
IF (LVERCOR.AND.LNHDYN) LVERCOR=.FALSE.

! * Reset NITPRHS and RC_PD1 to zero when necessary.
IF (.NOT.LRWSDLR) NITPRHS=0
IF (.NOT.(LNHDYN.AND.(NPDVAR==2).AND.LRWSDLR)) RC_PD1=0.0_JPRB

! * Take account of W vec(V) curvature terms (deep-layer formulations)?
IF (LVERCOR.OR.LRWSDLW) THEN
  IF (.NOT.LSLAG) THEN
    ! LCURVW should be T in this case (namelist value ignored).
    LCURVW=.TRUE.
  ENDIF 
ELSE
  ! LCURVW should be F in this case (namelist value ignored).
  LCURVW=.FALSE.
ENDIF

! * Isotropic Rayleigh friction.
!!IF (.NOT.LRFRIC) THEN
!!  LRFRICISOTR=.FALSE.
!!ENDIF

!*       2.3   Final set up of model internal keys LSLHD and COMAD

! LSLHD/LCOMAD SHOULD NOT be modified further, but additional checkings will be required in SUCTRL_GFLATTR.
LSLHD =LSLHD_W .OR. LSLHD_T .OR. LSLHD_SPD .OR. LSLHD_SVD .OR. LSLHD_GFL
LCOMAD=LCOMAD_W .OR. LCOMAD_T .OR. LCOMAD_SPD .OR. LCOMAD_SVD .OR. LCOMAD_SP .OR. LCOMAD_GFL

!*       2.4   Adjusting of SLHDKMIN, set-up LSLHDQUAD

IF ( LSLHD_OLD.AND.(SLHDKMIN /= 0.0_JPRB) ) THEN
  SLHDKMIN=0.0_JPRB
  WRITE(KULOUT,*) 'SUDYNA: Warning!'
  WRITE(KULOUT,*) '  SLHDKMIN reset to zero for LSLHD_OLD.'
ENDIF
IF(SLHDKREF == -1.0_JPRB) SLHDKREF = SLHDKMIN

! WARNING: Using non-zero SLHDKMIN redefines weights for high order
! semi-Lagrangian interpolators (subroutines LAIDDI, LAITRI) for
! all advected fields, even if they are not subject to SLHD scheme.
! Computation of modified interpolation weights uses same auxiliary
! quantities as the new SLHD interpolators. Their initialization
! is controlled by internal key LSLHDQUAD.

LSLHDQUAD=(SLHDKMIN /= 0.0_JPRB) .OR. &
 & (LSLHD.AND.(.NOT.LSLHD_OLD).AND.(SLHDKMAX /= 0.0_JPRB))

!*       2.5   Additional settings

LNHX=LNHDYN.AND.(NVDVAR==4).AND. &
 & (.NOT.(LGWADV.AND.(ND4SYS==1).AND.(.NOT.L3DTURB)))
!! Above more selective LNHX determination can be perhaps simplified to:
!LNHX=LNHDYN.AND.(NVDVAR==4)

! ky: ideally LNHXDER should be T only if the derivatives of NHX are used,
!     but having a different value for LNHX and LNHXDER seems to be problematic
!     for spectral transforms, so for the time being LNHXDER is set = LNHX.
!!neu LNHXDER=LNHDYN.AND.(NVDVAR==4).AND.(.NOT.(LGWADV))
LNHXDER=LNHX

ALLOCATE(MGRBACV(NACV))
MGRBACV(:) = -99_JPIM
IF (LJB_ACV) THEN 
  MGRBACV(:) = (/ (NGRBALPHA + IACV - 1_JPIM, IACV = 1, NACV) /)
ENDIF

ALLOCATE(MHYBRIDVAR(5))
MHYBRIDVAR = (/NGRBLNSP,NGRBQ,NGRBT,NGRBD,NGRBVO/)

!*       2.6   Some tests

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
  !     for the linear terms of "dver" equation, and they are not coded.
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

!* --- Tests on NGWADVSI ---
IF (NGWADVSI<1 .OR. NGWADVSI>2) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' NGWADVSI should be 1 or 2.'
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

!* --- Tests on SLHD variables ---

! Use SLHD scheme with Eulerian advection?
IF (LSLHD.AND.(.NOT.LSLAG)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' SLHD scheme acts only with SL advection!'
ENDIF

! Use SLHD in Arpege?
IF (LSLHD.AND.(.NOT.(LELAM.OR.LECMWF))) THEN
  WRITE(KULOUT,*) ' SUDYNA: Warning!'
  WRITE(KULOUT,*) '   The setup of SLHD was never adapted to suite the setup of stretched geometry.'
ENDIF

! Use nonzero SLHDKMIN outside of SLHD scheme?
IF ((.NOT.LSLHD).AND.(SLHDKMIN /= 0)) THEN
  WRITE(KULOUT,*) ' SUDYNA: Warning!'
  WRITE(KULOUT,*) '   Nonzero SLHDKMIN redefines high order SL interpolator'
  WRITE(KULOUT,*) '   even if SLHD scheme is off.'
ENDIF

! Use SLHD with SLHDKMIN > SLHDKMAX?
IF ((LSLHD.AND.(.NOT.LSLHD_STATIC)).AND.(SLHDKMIN > SLHDKMAX)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' SLHDKMIN must not be greater than SLHDKMAX in diffusion mode!'
ENDIF

! Is SLHDKMIN out of bounds?
IF ((SLHDKMIN < -2.0_JPRB ).OR.(SLHDKMIN > 12.0_JPRB)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' SLHDKMIN is restricted to interval <-2,12>.'
ENDIF

! Is SLHDKMAX out of bounds?
IF (LSLHD_OLD) THEN
  IF ((SLHDKMAX < 0.0_JPRB ).OR.(SLHDKMAX > 5.0_JPRB)) THEN
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,*) ' SLHDKMAX is restricted to interval <0,5>.'
  ENDIF
ELSE
  IF ((SLHDKMAX < -2.0_JPRB ).OR.(SLHDKMAX > 12.0_JPRB)) THEN
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,*) ' SLHDKMAX is restricted to interval <-2,12>.'
  ENDIF
ENDIF

! Is SLHDEPSH out of bounds?
IF ((SLHDEPSH < 0.0_JPRB ).OR.(SLHDEPSH > 0.5_JPRB )) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) &
   & ' SLHDEPSH must be within interval <0,0.5>.'
ENDIF

! Is SLHDEPSV out of bounds?
IF ((SLHDEPSV < 0.0_JPRB ).OR.(SLHDEPSV > 0.5_JPRB )) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) &
   & ' SLHDEPSV must be within interval <0,0.5>.'
ENDIF

!* --- Tests on COMAD variables ---
! Use LCOMAD with Eulerian advection?
IF (LCOMAD.AND.(.NOT.LSLAG)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LCOMAD acts only with SL advection!'
ENDIF
! LCOMADH or LCOMADV has to be .T. if LCOMAD=.T.
IF (LCOMAD .AND.((.NOT. LCOMADH) .AND. (.NOT. LCOMADV)) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) 'LCOMADH or LCOMADV has to be .T. if LCOMAD=.T.'
ENDIF
! LCOMADH and LCOMADV must to be .F. if LCOMAD=.F.
IF ((.NOT. LCOMAD) .AND.(LCOMADH .OR. LCOMADV) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) 'LCOMADH and LCOMADV have to be .F. if LCOMAD=.F.'
ENDIF
! must not have COMAD_x and SLHD_x together
IF ((LCOMAD_W .AND. LSLHD_W).OR.(LCOMAD_T .AND. LSLHD_T) &
 & .OR.(LCOMAD_SPD .AND. LSLHD_SPD).OR.(LCOMAD_SVD .AND. LSLHD_SVD) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) 'COMAD and SLHD can not be used at the same time for the same variable'
ENDIF

!* --- Tests on ND4SYS ---

IF (.NOT.(LSLAG.AND.LNHDYN.AND.(NVDVAR == 4)) .AND. (ND4SYS == 2)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) '(LSLAG.AND.LNHDYN.AND.(NVDVAR == 4))=F: use ND4SYS=1.'
ENDIF
IF (.NOT.(ND4SYS == 1 .OR. ND4SYS == 2)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' Allowed values for ND4SYS are 1 or 2.'
ENDIF

!* --- Tests on Wood & Staniforth deep-layer equations keys ---

IF( LRWSDLR2.AND.(.NOT.LRWSDLR) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' If LRWSDLR2=T, LRWSDLR should be T.'
ENDIF
IF( LRWSDLG.AND.(.NOT.LRWSDLR) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' If LRWSDLG=T, LRWSDLR should be T.'
ENDIF
IF( LRWSDLW.AND.LNHDYN.AND.(.NOT.LNH_PDVD) ) THEN
  ! Not yet coded case.
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRWSDLW=T in NH currently requires LNH_PDVD=T.'
ENDIF
IF( LRWSDLR.AND..NOT.LNHDYN ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRWSDLR=T is not coded in a hydrostatic model.'
ENDIF
IF( LRWSDLR.AND.LNHDYN.AND.(.NOT.LNH_PDVD) ) THEN
  ! Not yet coded case.
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRWSDLR=T in NH currently requires LNH_PDVD=T.'
ENDIF
IF( LRWSDLG.AND..NOT.LNHDYN ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRWSDLG=T is not coded in a hydrostatic model.'
ENDIF
IF( LRWSDLG.AND.LNHDYN.AND.(.NOT.LNH_PDVD) ) THEN
  ! Not yet coded case.
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRWSDLG=T in NH currently requires LNH_PDVD=T.'
ENDIF

!* --- Tests on LSLDIA ---

IF( LSLDIA.AND.LRPLANE ) THEN
  ! Not yet coded case.
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LSLDIA is not coded for LRPLANE=T.'
ENDIF

!* --- Tests on LRALTVDISP ---
IF( LRALTVDISP.AND.(.NOT.LSLAG) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRALTVDISP must be F for Eulerian advection scheme.'
ENDIF

!* --- Tests on SETTLS and NESC keys ---

! * Keys SETTLS.. can be T only for SL2TL advection.
IF ( (LSETTLST.OR.LSETTLSV.OR.LSETTLS).AND..NOT.LTWOTL ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LTWOTL=F requires LSETTLST=LSETTLSV=LSETTLS=F '
ENDIF

! * Keys NESC.. can be T only for SL2TL advection.
IF ( (LNESCT.OR.LNESCV.OR.LNESC).AND..NOT.LTWOTL ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LTWOTL=F requires LNESCT=LNESCV=LNESC=F '
ENDIF

! * Keys NESC and SETTLS are exclusive.
IF( LNESCT.AND.LSETTLST )THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LNESCT and LSETTLST cannot be both TRUE'
ENDIF
IF( LNESCV.AND.LSETTLSV )THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LNESCV and LSETTLSV cannot be both TRUE'
ENDIF
IF( LNESC.AND.LSETTLS )THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LNESC and LSETTLS cannot be both TRUE'
ENDIF
  
! * Additional testings.
IF (.NOT.LR2D) THEN
  ! * Use .NOT.(LNESCT.OR.LSETTLST)=T (not coded any more)?
  IF (LSLAG.AND.LTWOTL.AND.(.NOT.(LNESCT.OR.LSETTLST))) THEN
    ! * Use SL2TL scheme with LNESCT=F and LSETTLST=F?
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,*) ' LNESCT or LSETTLST must be T in the SL2TL.'
  ENDIF
  ! * Use .NOT.(LNESCV.OR.LSETTLSV)=T (not coded any more)?
  IF (LSLAG.AND.LTWOTL.AND.(.NOT.(LNESCV.OR.LSETTLSV))) THEN
    ! * Use SL2TL scheme with LNESCV=F and LSETTLSV=F?
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,*) ' LNESCV or LSETTLSV must be T in the SL2TL.'
  ENDIF
  ! * Use .NOT.(LNESC.OR.LSETTLS)=T when not coded?
  IF (LGWADV.AND.LSLAG.AND.LTWOTL.AND.(.NOT.(LNESC.OR.LSETTLS))) THEN
    ! * Use SL2TL scheme with LNESC=F and LSETTLS=F when LGWADV=true?
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,*) ' LGWADV=T requires LNESC=T or LSETTLS=T in the SL2TL.'
  ENDIF
ENDIF 

!* --- Tests on LPC_FULL and LPC_CHEAP keys ---
  
! *  Use LPC_CHEAP when not available?
IF ( LPC_CHEAP.AND..NOT.LPC_FULL ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LPC_CHEAP (cheap PC_FULL scheme) HAS MEANING ONLY WITH PC SCHEME LPC_FULL'
ENDIF
IF ( LPC_CHEAP.AND..NOT.LSLAG ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LPC_CHEAP IS CODED ONLY IN THE SL SCHEME'
ENDIF
IF ( LPC_CHEAP.AND..NOT.LNESC ) THEN
  ! LPC_CHEAP is not coded for extrapolating schemes in the eqns RHS
  !  (for LNESC=F interpolated quantities are not the same ones
  !  at the predictor and corrector steps, and the LPC_CHEAP code
  !  currently assumes that they are identical; changes are to be expected
  !  at least in lattex.F90, lattex_dnt.F90, lattes.F90, lavabo.F90,
  !  lapineb.F90, larcinb.F90, suslb.F90, ptrslb1.F90 due to additional
  !  SL interpolations to code in the predictor step).
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LPC_CHEAP WITH .NOT.LNESC not yet coded'
ENDIF

! * Use LPC_FULL for SL3TL (not coded)?
IF ( LPC_FULL.AND.(.NOT.LTWOTL.AND.LSLAG) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LPC_FULL is not yet coded for SL3TL scheme'
ENDIF

! * Use LRUBC=T without LPC_FULL (not allowed)?
IF ( LRUBC .AND. .NOT.LPC_FULL ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' When LRUBC=true, LPC_FULL must be T'
ENDIF

!* --- Tests on LRUBC ---

! * Use LRUBC in spherical geometry (not allowed)?
IF (LRUBC .AND. .NOT.LELAM) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRUBC=T can be used with LAM models only'
ENDIF

! * Use LRUBC with improper options for vertical discretisations?
IF ( LRUBC .AND. (LVERTFE .OR. NDLNPR /= 1) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' LRUBC=T requires FD vertical discretisation and NDLNPR=1 '
ENDIF

!* --- Tests on L3DTURB ---

IF (L3DTURB.AND.(.NOT.LSLAG)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' L3DTURB=.T. works only with SL advection!'
ENDIF
IF (L3DTURB.AND.(NCONF /= 1)) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SUDYNA: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,*) ' L3DTURB=.T. works only with configuration 001'
ENDIF


IF (IERR >= 1) THEN
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SUDYNA: ABOR1 CALLED')
ENDIF

!*      2.7   dynamical core setup 

CALL SUDYNCORE

!*      2.8   YOMCVER setup (VFE keys)

CALL SUCVER

! * (LAPRXPK,NDLNPR) reset to (T,0) if LVERTFE=T
IF (LVERTFE) THEN
  LAPRXPK=.TRUE.
  WRITE(UNIT=KULOUT,FMT='('' SUDYNA: VFE => LAPRXPK reset to TRUE '')')
  NDLNPR=0
  WRITE(UNIT=KULOUT,FMT='('' SUDYNA: VFE => NDLNPR reset to 0 '')')
ENDIF

!*      2.9   LSLINL.. keys

! Separate linear from other terms in continuity equation
LSLINLC2=LNHDYN.AND.LNH_PDVD.AND.(LTWOTL.AND.LGWADV.AND.LSETTLS)
! Separate linear from other terms in other equations
LSLINL=LNHDYN.AND.LNH_PDVD.AND.(LTWOTL.AND.LGWADV.AND.LSETTLS)

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------
IF(JPRB==JPRD)THEN
   WRITE(UNIT=KULOUT,FMT='('' The model is using double precision. '')') 
ELSE
   WRITE(UNIT=KULOUT,FMT='('' The model is using single precision. '')') 
END IF
WRITE(UNIT=KULOUT,FMT='('' Printings of YOMDYNA/NAMDYNA variables '')')
WRITE(UNIT=KULOUT,FMT='('' LGWADV = '',L2)') LGWADV
WRITE(UNIT=KULOUT,FMT='('' NGWADVSI = '',I2)') NGWADVSI
WRITE(UNIT=KULOUT,FMT='('' LRDBBC = '',L2)') LRDBBC
WRITE(UNIT=KULOUT,FMT='('' NPDVAR = '',I2)') NPDVAR
WRITE(UNIT=KULOUT,FMT='('' NVDVAR = '',I2)') NVDVAR
WRITE(UNIT=KULOUT,FMT='('' LNH_PDVD = '',L2)') LNH_PDVD
WRITE(UNIT=KULOUT,FMT='('' LSLHD_W       = '',L2)') LSLHD_W
WRITE(UNIT=KULOUT,FMT='('' LSLHD_T       = '',L2)') LSLHD_T
WRITE(UNIT=KULOUT,FMT='('' LSLHD_SPD     = '',L2)') LSLHD_SPD
WRITE(UNIT=KULOUT,FMT='('' LSLHD_SVD     = '',L2)') LSLHD_SVD
WRITE(UNIT=KULOUT,FMT='('' LSLHD_GFL     = '',L2)') LSLHD_GFL
WRITE(UNIT=KULOUT,FMT='('' LSLHD         = '',L2)') LSLHD
WRITE(UNIT=KULOUT,FMT='('' LSLHDQUAD     = '',L2)') LSLHDQUAD
WRITE(UNIT=KULOUT,FMT='('' LSLHD_OLD     = '',L2)') LSLHD_OLD
WRITE(UNIT=KULOUT,FMT='('' LSLHD_STATIC  = '',L2)') LSLHD_STATIC
WRITE(UNIT=KULOUT,FMT='('' SLHDKMIN      = '',E10.4)') SLHDKMIN
WRITE(UNIT=KULOUT,FMT='('' SLHDKMAX      = '',E10.4)') SLHDKMAX
WRITE(UNIT=KULOUT,FMT='('' SLHDKREF= '',E14.8)') SLHDKREF
WRITE(UNIT=KULOUT,FMT='('' SLHDEPSH      = '',E10.4)') SLHDEPSH
WRITE(UNIT=KULOUT,FMT='('' SLHDEPSV      = '',E10.4)') SLHDEPSV
WRITE(UNIT=KULOUT,FMT='('' LCOMAD        = '',L2)') LCOMAD
WRITE(UNIT=KULOUT,FMT='('' LCOMADH       = '',L2)') LCOMADH
WRITE(UNIT=KULOUT,FMT='('' LCOMADV       = '',L2)') LCOMADV
WRITE(UNIT=KULOUT,FMT='('' LCOMAD_W      = '',L2)') LCOMAD_W
WRITE(UNIT=KULOUT,FMT='('' LCOMAD_T      = '',L2)') LCOMAD_T
WRITE(UNIT=KULOUT,FMT='('' LCOMAD_SPD    = '',L2)') LCOMAD_SPD
WRITE(UNIT=KULOUT,FMT='('' LCOMAD_SVD    = '',L2)') LCOMAD_SVD
WRITE(UNIT=KULOUT,FMT='('' LCOMAD_SP     = '',L2)') LCOMAD_SP 
WRITE(UNIT=KULOUT,FMT='('' LCOMAD_GFL    = '',L2)') LCOMAD_GFL
WRITE(UNIT=KULOUT,FMT='('' ND4SYS = '',I1)') ND4SYS
WRITE(UNIT=KULOUT,FMT='('' LNHX = '',L2)') LNHX
WRITE(UNIT=KULOUT,FMT='('' LNHXDER = '',L2)') LNHXDER
WRITE(UNIT=KULOUT,FMT='('' LVERCOR = '',L2)') LVERCOR
WRITE(UNIT=KULOUT,FMT='('' LRWSDLW = '',L2)') LRWSDLW
WRITE(UNIT=KULOUT,FMT='('' LRWSDLR = '',L2)') LRWSDLR
WRITE(UNIT=KULOUT,FMT='('' LRWSDLR2 = '',L2)') LRWSDLR2
WRITE(UNIT=KULOUT,FMT='('' LRWSDLG = '',L2)') LRWSDLG
WRITE(UNIT=KULOUT,FMT='('' NITPRHS = '',I8)') NITPRHS
WRITE(UNIT=KULOUT,FMT='('' RC_PD1 = '',E14.8)') RC_PD1
WRITE(UNIT=KULOUT,FMT='('' LSLDIA = '',L2)') LSLDIA
WRITE(UNIT=KULOUT,FMT='('' LGRADSP = '',L2)') LGRADSP
WRITE(UNIT=KULOUT,FMT='('' LGRADGP = '',L2)') LGRADGP
WRITE(UNIT=KULOUT,FMT='('' L3DTURB = '',L2)') L3DTURB
WRITE(UNIT=KULOUT,FMT='('' LAPRXPK = '',L2,'' NDLNPR = '',I2,'' RHYDR0 = '',E10.4)') &
 & LAPRXPK,NDLNPR,RHYDR0
WRITE(UNIT=KULOUT,FMT='('' LRUBC = '',L2)') LRUBC
WRITE(UNIT=KULOUT,FMT='('' LRALTVDISP = '',L2)') LRALTVDISP
WRITE(UNIT=KULOUT,FMT='('' LRPRSLTRJ = '',L2)') LRPRSLTRJ
WRITE(UNIT=KULOUT,FMT='('' LCURVW = '',L2)') LCURVW
!!WRITE(UNIT=KULOUT,FMT='('' Rayleigh friction: LRFRIC = '',L2,'' LRFRICISOTR = '',L2)') LRFRIC,LRFRICISOTR
WRITE(UNIT=KULOUT,FMT='('' LPC_FULL = '',L2)') LPC_FULL
WRITE(UNIT=KULOUT,FMT='('' LPC_CHEAP = '',L2)') LPC_CHEAP
WRITE(UNIT=KULOUT,FMT='('' LNESCT = '',L2)') LNESCT
WRITE(UNIT=KULOUT,FMT='('' LNESCV = '',L2)') LNESCV
WRITE(UNIT=KULOUT,FMT='('' LNESC = '',L2)') LNESC
WRITE(UNIT=KULOUT,FMT='('' LSETTLST = '',L2)') LSETTLST
WRITE(UNIT=KULOUT,FMT='('' LSETTLSV = '',L2)') LSETTLSV
WRITE(UNIT=KULOUT,FMT='('' LSETTLS = '',L2)') LSETTLS
WRITE(UNIT=KULOUT,FMT='('' LELTRA = '',L2)') LELTRA
WRITE(UNIT=KULOUT,FMT='('' LSLINLC2 = '',L2)') LSLINLC2
WRITE(UNIT=KULOUT,FMT='('' LSLINL = '',L2)') LSLINL
WRITE(UNIT=KULOUT,FMT='('' LDRY_ECMWF= '',L2)') LDRY_ECMWF
WRITE(UNIT=KULOUT,FMT='('' LJB_ACV = '',L2)') LJB_ACV
WRITE(UNIT=KULOUT,FMT='('' NACV = '',I3)') NACV
WRITE(UNIT=KULOUT,FMT='('' RACVS = '',E10.4)') RACVS

CALL PRT_CVER

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDYNA',1,ZHOOK_HANDLE)
END SUBROUTINE SUDYNA
