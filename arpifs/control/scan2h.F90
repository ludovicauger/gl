SUBROUTINE SCAN2H(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRLL
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX   ,NFLEVL  
USE YOMFPDIM , ONLY : NFPAUXB
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,LELAM    ,LPC_FULL ,&
 & LSLAG    ,LFPOS      
USE YOMLDDH  , ONLY : LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,LHDOUP
USE YOMIOS   , ONLY : NPCKFGX
USE YOMDYN   , ONLY : TSTEP    ,LFREIN   ,LCHDIF   ,RFREIN   ,FLCCRI   ,&
 & RDIVOR   ,RDIDIV   ,RDITG    ,RDIGFL   ,NCURRENT_ITER
USE YOMVX    , ONLY : VMAX     ,VCFL     ,VMAXBELOW
USE YOMCST   , ONLY : R1SA     ,RPI
USE YOMLUN   , ONLY : NULOUT
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMLAP   , ONLY : RLAPDI
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL   ,LFINDVSEP
USE GRIDPOINT_BUFFERS , ONLY : ALLOCATED_GRIDPOINT_BUFFER ,&
 & ALLOCATE_GRIDPOINT_BUFFER  
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YEMGEO   , ONLY : ELX      ,ELY
USE MPL_MODULE

#ifdef DOC

!**** *SCAN2H* - Caller for SCAN2M*

!     Purpose.
!     --------
!        Prepare for calling SCAN2MDM.
!        Calls SCAN2MDM - interface to grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2H(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MDM  - comp. in grid-point space
!     ----------   
!                  ZERODDH - zero DDH fields
!                  USER_CLOCK - timing

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        R. El Khatib : 93-05-10 Spectral brake"
!        Modified : 93-01-18 M.Hamrud (use only one Fourier file)
!        Modified by K. YESSAD and R. EL KHATIB: 18/02/1994:
!                         Harmonisation of enhanced diffusions (LFREIN).
!        Modified : 94-04-05 Ryad El Khatib (Full-POS implementation)
!        Modified : 94-04-08 M.Hamrud (upper air grid point workfile)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified by D. Dent (OCTOBER 1997): replace SECOND by USER_CLOCK
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified : 00-02-10 C. Temperton (NVSEP, used in S/L adjoint)
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified 00-04-18 by M. Szczech: add horizontal diffusion for O3.
!        R. El Khatib : 00-07-28 fullpos buffer 2 only in  new conf. 'G'  ;
!                    reorganize fullpos conf(5:5)
!        Modified 00-08-03 by M.Hamrud : remove shared memory option
!        R. El Khatib : 02-21-20 Fullpos B-level distribution + rm IO scheme
!        R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad 04-11-15: debugging in enhanced diffusion + minor cleanings
!        20-Feb-2005 J. Vivoda     2D vertical model fix
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ICFL, JLEV, JN, ILEV0,JGFL, IVMAX(1)
LOGICAL :: LLDUM, LLVFP
REAL(KIND=JPRB) :: ZCFLX, ZDIVOR, ZFACFR, ZVCFL, ZVMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ini1scan2m.intfb.h"
#include "scan2mdm.intfb.h"
#include "zeroddh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2H',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT SPACE.
!              -------------------------------------------

!*    1.1   INITIAL SETTINGS

IF (NCONF == 1) THEN
  IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) CALL ZERODDH
ENDIF
IF ( ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) &
 & .AND. (.NOT.LSLAG.AND.(CDCONF(4:4) /= '0')) ) THEN
  ! Reset max wind*map factor
  ! (Remark: for the corrector step of LPC_OLD it is currently
  ! assumed that the VMAX and VCFL of the predictor step are re-used)
  VMAX(:)=0.0_JPRB
  VCFL(:)=0.0_JPRB
ENDIF

!*    1.2   ALLOCATE AUXILIARY BUFFER FOR PRESSURE LEVEL POST PROCESSING

CALL INI1SCAN2M(CDCONF,NCONF,LLDUM,LLDUM,LLVFP,LLDUM,LLDUM)
IF (.NOT.LFPOS.AND..NOT.ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF).AND.LLVFP) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GAUXBUF',GAUXBUF,NFPAUXB,NPCKFGX)
ENDIF

!*    1.3   CALLS GRID-POINT CALCULATIONS

CALL SCAN2MDM(CDCONF)

!*    1.4   MAX WIND DIAGNOSTIC (FOR ENHANCED DIFFUSION)

IF ( ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) &
 & .AND. (.NOT.LSLAG.AND.(CDCONF(4:4) /= '0')) ) THEN

  !  Compute and communicate global VMAX for DM version

  IF (NPROC > 1) THEN
    CALL MPL_ALLREDUCE(VMAX,'MAX',CDSTRING='SCAN2H:')
    CALL MPL_ALLREDUCE(VCFL,'MAX',CDSTRING='SCAN2H:')
  ENDIF
  ZVCFL=0.0_JPRB
  DO JLEV=1,NFLEVG
    VMAX(JLEV)=SQRT(2.0_JPRB*VMAX(JLEV))
    IF(VCFL(JLEV) > ZVCFL) THEN
      ZVCFL=VCFL(JLEV)
      ICFL=JLEV
    ENDIF
  ENDDO

  IF (LFREIN) THEN
    ZVMAX=0.0_JPRB
    DO JLEV=NFLEVG,1,-1
      ZVMAX=MAX(ZVMAX,VMAX(JLEV))
      VMAXBELOW(JLEV)=ZVMAX
    ENDDO
  ENDIF
    
  IF(LCHDIF) THEN

    IF (LELAM) THEN
      WRITE(NULOUT,*) ' SCAN2H: option LCHDIF=T not available in ALADIN.'
      CALL ABOR1('SCAN2H')
    ENDIF

    ! ILEV0 is the ordinal of the first level for this processor
    ! in the interval 1:NFLEVG
    ILEV0=NPTRLL(MYSETV) - 1
    DO JLEV=1,NFLEVL
      ZDIVOR=RDIVOR(JLEV,NSMAX)
      DO JN=1,NSMAX
        ZCFLX=TSTEP*SQRT(ABS(RLAPDI(JN)))*VMAX(JLEV+ILEV0)
        ZFACFR=RFREIN*MAX(0.0_JPRB,ZCFLX-FLCCRI)/TSTEP
        RDIVOR(JLEV,JN)=RDIVOR(JLEV,JN)+RDIVOR(JLEV,JN)*ZFACFR*TSTEP+ZFACFR
        RDIDIV(JLEV,JN)=RDIDIV(JLEV,JN)+RDIDIV(JLEV,JN)*&
         & ZFACFR*TSTEP+ZFACFR  
      ENDDO
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LSP) THEN
          DO JN=1,NSMAX
            ZCFLX=TSTEP*SQRT(ABS(RLAPDI(JN)))*VMAX(JLEV+ILEV0)
            ZFACFR=RFREIN*MAX(0.0_JPRB,ZCFLX-FLCCRI)/TSTEP
            RDIGFL(JLEV,JN,YGFLC(JGFL)%MPSP)=RDIGFL(JLEV,JN,YGFLC(JGFL)%MPSP)*&
             & ZFACFR*TSTEP+ZFACFR  
          ENDDO
        ENDIF
      ENDDO

      WRITE(NULOUT,FMT='('' LEVEL = '',I3,'' MAX WIND='',&
       & F4.0,'' DIFF COEFF CHANGED FROM '',E10.3,'' TO '',&
       & E10.3,'' FOR N='',I4)') &
       & JLEV+ILEV0,VMAX(JLEV+ILEV0),ZDIVOR,RDIVOR(JLEV,NSMAX),NSMAX  
    ENDDO
    DO JLEV=1,NFLEVG
      DO JN=1,NSMAX
        ZCFLX=TSTEP*SQRT(ABS(RLAPDI(JN)))*VMAX(JLEV)
        ZFACFR=RFREIN*MAX(0.0_JPRB,ZCFLX-FLCCRI)/TSTEP
        RDITG(JLEV,JN)=RDITG(JLEV,JN)+RDITG(JLEV,JN)*&
         & ZFACFR*TSTEP+ZFACFR  
      ENDDO
    ENDDO
    LCHDIF=.FALSE.

  ENDIF

  ! Compute max cfl criterion and prints it.
  ! For the corrector step of LPC_OLD (NH model) one re-uses
  !  the CFL computed at the predictor step for the enhanced
  !  diffusion which is done at the last step of the corrector
  !  step (because in the corrector step, for some options,
  !  some intermediate quantities may be missing to recompute
  !  it properly).
  !  If LPC_OLD=T the printings are done once (at the predictor step).

  ZVMAX=MAXVAL(VMAX)
  IVMAX=MAXLOC(VMAX)
  IF (LELAM) THEN
    IF (NMSMAX==0) THEN
      ZCFLX=TSTEP*ZVMAX*2._JPRB*RPI*&
       & SQRT(1._JPRB/((ELY/REAL(NSMAX,JPRB))**2))
    ELSEIF (NSMAX==0) THEN
      ZCFLX=TSTEP*ZVMAX*2._JPRB*RPI*&
       & SQRT(1._JPRB/((ELX/REAL(NMSMAX,JPRB))**2))
    ELSE
      ZCFLX=TSTEP*ZVMAX*2._JPRB*RPI*&
       & SQRT(1._JPRB/((ELX/REAL(NMSMAX,JPRB))**2+(ELY/REAL(NSMAX,JPRB))**2))
    ENDIF
  ELSE
    ZCFLX=TSTEP*ZVMAX*SQRT(REAL(NSMAX*(NSMAX+1),JPRB))*R1SA
  ENDIF

  WRITE(NULOUT,FMT='('' CFL CRITERION = '',F6.3,'' AT LEVEL '',I3,&
   & '' MAX WIND*MAP FACTOR = '',F4.0,'' VERTICAL CFL = '',&
   & F6.3,'' AT LEVEL '',I3)')ZCFLX,IVMAX(1),ZVMAX,ZVCFL,ICFL

ENDIF

!*    1.5   COMMUNICATE NVSEPC AND NVSEPL

IF (NPROC > 1.AND.LFINDVSEP) THEN
  CALL GSTATS(521,0)
  CALL MPL_ALLREDUCE(NVSEPC,'MAX',CDSTRING='SCAN2H:')
  CALL MPL_ALLREDUCE(NVSEPL,'MAX',CDSTRING='SCAN2H:')
  CALL GSTATS(521,1)
ENDIF

8 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2H',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2H
