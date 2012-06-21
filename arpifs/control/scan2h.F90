SUBROUTINE SCAN2H(CDCONF)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRLL
USE YOMDIM   , ONLY : NDLSUR   ,&
            &NFLEVG   ,NPROMA   ,NSMAX    ,NGPBLKS  ,LGPUA    ,&
            &NFPAUXB  ,NFLEVL
USE YOMCT0   , ONLY : NCONF    ,NFFTCR   ,NSTOP    ,&
            &NPROC    ,&
            &LSLAG    ,LFPOS    ,&
            &LOBSC1   ,LALLOPR
USE YOMFFT   , ONLY : NFFTW
USE YOMLDDH  , ONLY : LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,LHDOUP
USE YOMIOS   , ONLY : NPCKFGX  ,NEXPBGX
USE YOMSC2   , ONLY : NSLWIDE  ,&
            &NSLB1    ,NSLB2    ,NOBB1    ,NFLDSLB1 ,NFLDSLB2 ,&
            &NFLDOBB1 ,NFPB1
USE YOMCFU   , ONLY : LCUMFU
USE YOMXFU   , ONLY : LXFU
USE YOMDYN   , ONLY : TSTEP    ,LFREIN   ,LCHDIF  ,RFREIN    ,&
            &FLCCRI   ,RDIVOR   ,RDIDIV   ,RDITG   ,RDIQ     ,&
            &RDIO3
USE YOMVX    , ONLY : NVXTSK   ,VMAX     ,VCFL
USE YOMCST   , ONLY : R1SA
USE YOMLUN   , ONLY : NULOUT
USE YOMFP4   , ONLY : NAUXFPB  ,NGT0FPB  ,NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMFPSC2 , ONLY : NFPTBSRL
USE PTRFPB2  , ONLY : NFPVT0
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMCT3   , ONLY : NSTEP
USE YOMLAP   , ONLY : RLAPDI
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL   ,LFINDVSEP
USE GRIDPOINT_BUFFERS , ONLY : ALLOCATED_GRIDPOINT_BUFFER ,&
                             & ALLOCATE_GRIDPOINT_BUFFER
USE MPL_MODULE

#ifdef DOC

!**** *SCAN2H* - Caller for SCAN2M*

!     Purpose.
!     --------
!        Prepare for calling SCAN2M by setting
!        up IO-scheme etc. Call SCAN2M - multi-tasking interface
!        to Fourier and grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2H(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MSM/DM  - comp. in fourier/grid-point space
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
!      R. El Khatib : 00-07-28 fullpos buffer 2 only in  new conf. 'G'  ;
!                    reorganize fullpos conf(5:5)
!        Modified 00-08-03 by M.Hamrud : remove shared memory option
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



CHARACTER*9 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICFL, IDIM2FP1, IDUM, IGLN, IGLX, IMAXRECS,&
             &IOBB1, IREADS, IWORK, J, JGL, JJPROC, JLEV, &
             &JN, JROC, ILEV0

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDUM, LLHFP, LLVFP

!     LOCAL REAL SCALARS
REAL_B :: ZCFLX, ZDIVOR, ZDUM, ZFACFR, ZVCFL, ZVMAX

!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT/FOURIER SPACE.
!              ---------------------------------------------------

IF (NCONF == 1) THEN
  IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) CALL ZERODDH
ENDIF
IF (.NOT.LSLAG.AND.(CDCONF(4:4) /= '0')) THEN
!       Reset max wind*map factor
  VMAX(:)=_ZERO_
  VCFL(:)=_ZERO_
ENDIF

LLHFP=(CDCONF(5:5) == 'A').OR.(CDCONF(5:5) == 'I')&
  &.OR.(CDCONF(5:5) == 'P').OR.(CDCONF(5:5) == 'C')&
  &.OR.(CDCONF(5:5) == 'X').OR.(CDCONF(5:5) == 'G')


!*    1.2   ALLOCATE BUFFERS,RESET BUFFER POINTERS


IDIM2FP1=0
IF (LLHFP) THEN
  IF (CDCONF(5:5) == 'A'.OR.CDCONF(5:5) == 'I') THEN
    IDIM2FP1=NGT0FPB+NAUXFPB
  ELSEIF (CDCONF(5:5) == 'P'.OR.CDCONF(5:5) == 'C'.OR.&
   &CDCONF(5:5) == 'X') THEN
    IDIM2FP1=NPHYFPB+NCFUFPB+NXFUFPB
  ELSEIF (CDCONF(5:5) == 'G') THEN
    IDIM2FP1=NFPVT0
  ENDIF
ENDIF

!*    1.2.1 ALLOCATE AUXILIARY BUFFER FOR PRESSURE LEVEL POST PROCESSING

CALL INI1SCAN2M(CDCONF,NCONF,LLDUM,LLDUM,LLVFP,LLDUM,LLDUM)
IF (.NOT.LFPOS.AND..NOT.ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF).AND.LLVFP) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GAUXBUF',GAUXBUF,NFPAUXB,NPCKFGX,NEXPBGX)
ENDIF


IWORK=NDLSUR*NFFTW*NFFTCR
CALL SCAN2MDM(CDCONF,IWORK,IDIM2FP1)


!*    1.6   MAX WIND DIAGNOSTIC

IF (.NOT.LSLAG.AND.CDCONF(4:4) /= '0') THEN

!  Compute and communicate global VMAX for DM version

  IF (NPROC > 1) THEN
    CALL MPL_ALLREDUCE(VMAX,'MAX')
    CALL MPL_ALLREDUCE(VCFL,'MAX')
  ENDIF
  ZVCFL=_ZERO_
  DO JLEV=1,NFLEVG
    VMAX(JLEV)=SQRT(_TWO_*VMAX(JLEV))
    IF(VCFL(JLEV) > ZVCFL) THEN
      ZVCFL=VCFL(JLEV)
      ICFL=JLEV
    ENDIF
  ENDDO
  IF(LCHDIF) THEN
!  ILEV0 is the ordinal of the first level for this processor
!  in the interval 1:NFLEVG
    ILEV0=NPTRLL(MYSETV) - 1
    DO JLEV=1,NFLEVL
      ZDIVOR=RDIVOR(JLEV,NSMAX)
      DO JN=1,NSMAX
        ZCFLX=TSTEP*SQRT(ABS(RLAPDI(JN)))*VMAX(JLEV+ILEV0)
        ZFACFR=RFREIN*MAX(_ZERO_,ZCFLX-FLCCRI)/TSTEP
        RDIVOR(JLEV,JN)=RDIVOR(JLEV,JN)+RDIVOR(JLEV,JN)*ZFACFR*TSTEP+ZFACFR
        RDIDIV(JLEV,JN)=RDIDIV(JLEV,JN)+RDIDIV(JLEV,JN)*&
         &ZFACFR*TSTEP+ZFACFR
        RDIQ(JLEV,JN)=RDIQ(JLEV,JN)+RDIQ(JLEV,JN)*&
         &ZFACFR*TSTEP+ZFACFR
        RDIO3(JLEV,JN)=RDIO3(JLEV,JN)+RDIO3(JLEV,JN)*&
         &ZFACFR*TSTEP+ZFACFR
      ENDDO
      WRITE(NULOUT,FMT='('' LEVEL = '',I3,'' MAX WIND='',&
       &F4.0,'' DIFF COEFF CHANGED FROM '',E10.3,'' TO '',&
       &E10.3,'' FOR N='',I4)') &
       &JLEV+ILEV0,VMAX(JLEV+ILEV0),ZDIVOR,RDIVOR(JLEV,NSMAX),NSMAX
    ENDDO
    DO JLEV=1,NFLEVG
      DO JN=1,NSMAX
        ZCFLX=TSTEP*SQRT(ABS(RLAPDI(JN)))*VMAX(JLEV)
        ZFACFR=RFREIN*MAX(_ZERO_,ZCFLX-FLCCRI)/TSTEP
        RDITG(JLEV,JN)=RDITG(JLEV,JN)+RDITG(JLEV,JN)*&
         &ZFACFR*TSTEP+ZFACFR
      ENDDO
    ENDDO
    LCHDIF=.FALSE.
  ENDIF
  ZVMAX=MAXVAL(VMAX)
!        Compute max cfl criterion
  ZCFLX=TSTEP*SQRT(REAL(NSMAX*(NSMAX+1),JPRB))*R1SA*ZVMAX
  WRITE(NULOUT,FMT='('' CFL CRITERION = '',F6.3,&
   &'' MAX WIND*MAP FACTOR = '',F4.0,'' VERTICAL CFL = '',&
   &F6.3,'' AT LEVEL '',I3)')ZCFLX,ZVMAX,ZVCFL,ICFL
ENDIF

IF (NPROC > 1.AND.LFINDVSEP) THEN
  CALL MPL_ALLREDUCE(NVSEPC,'MAX')
  CALL MPL_ALLREDUCE(NVSEPL,'MAX')
ENDIF

8 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SCAN2H
