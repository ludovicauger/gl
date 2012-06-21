SUBROUTINE SUSCAL


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NUMP     ,LSPO3    ,NFD2D
USE YOMDIMO  , ONLY : NOBTOV
USE YOMDYN   , ONLY : SIDELP   ,REFGEO   ,SITR     ,&
            &SIRPRG   ,SIRPRN
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS
USE YOMSENS  , ONLY : NPSCAL
USE YOMCST   , ONLY : RCPD     ,RLVTT
USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN   ,RLAPDI
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
            &SPT      ,SPQ      ,SPO3     ,SPSP     ,SPOR
USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT,SCALP_DV ,&
            &SCALPSQRT_DV       ,NVATOVV
USE YOMVAR   , ONLY : LTOVSCV
USE YOMLCZ   , ONLY : NLANNORM ,COEQTERM ,LSCALC   ,LFORCE
USE YOMMP    , ONLY : MYPROC   ,MYLEVS   ,NPSP
USE YOMGRB   , ONLY : NSEC1
USE YOMCT0B  , ONLY : LECMWF
USE YOMCAIN  , ONLY : CAIN     ,CAININ
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES
USE YOM_DISTRIBUTED_VECTORS
USE YOMTVRAD , ONLY : TOVSCVX

USE YOMVAR  , ONLY: LJCDFI

#ifdef DOC

!**** *SUSCAL*  - Initialize scalar product for variational job

!     Purpose.
!     --------
!           Initialize scalar product used for e.g. the minimization
!        and testing of adjoints.
!**   Interface.
!     ----------
!        *CALL* *SUSCAL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Array SCALP in YOMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    CAININ - inverse of the Canonical injection
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!     Original    87-10-15
!     W.HECKLEY   91-02-20
!     R.Buizza    92-02-25 : For computation of optimal pert
!     P.Courtier  92-06-15 : Bug if NLOSP=1
!     W.HECKLEY   92-09-22 : Provision for NCNTVAR=3
!     L.Labbe     93-04-13 : Term for orography in S.W.
!     F.Rabier    93-12-10 : For configutaion 801
!     L.Isaksen   95-06-06 : Reordering of spectral arrays
!     M.Hamrud    95-12-12 : Prep. for distr.mem.
!     M.Hamrud    95-12-15 : Remove  NCNTVAR=3
!     L.Isaksen   96-02-20 : Adapted for Message Passing
!     R.Buizza    96-03-08 : More norm choices for conf 601 (SVs)
!     R.B. & J.F.Mahfouf 96-03-08 : Wq weights for conf 601 (SVs)
!     R. Buizza   96-07-31 : Wq weights written in GRIB (conf 601)
!     E.Andersson 96-08-01 : Precalculate SQRT(SCALP)
!     E.Holm      97-12-15 : Ozone included
!     M.Hamrud    98-01-10 : Scalp etc. also as distributed vectors
!     M.Hamrud    98-03-06 : Stop over-writing spectral orography
!     E.Andersson 98-07-06 : TOVS control variable
!     T. Bergot   98-08    : SCALP in FA format (601)
!     Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!    ----------------------------------------------------------------
#endif

IMPLICIT NONE

REAL_B :: ZSCAL(NVADIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IESCA, ILEV, IM, INM, IOMASTER, IRET, JIR,&
             &JLEV, JMLOC, JN, JSCALE

!     LOCAL REAL SCALARS
REAL_B :: ZMFACT, ZRGEO, ZSIQR


!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

SPA3(:,:,:) = _ONE_
IF(NPSP == 1) THEN       ! I have surface pressure on my processor
  SPA2(:,1:NFD2D)=_ONE_
ENDIF
IF(LTOVSCV) TOVSCVX(:,:)=_ONE_
ZSIQR=1.E-5_JPRB

!     Energy in configuration 601 - Modification Roberto Buizza
!     - if NLANNORM=1 norm=total energy with q-term
!     - if NLANNORM=2 norm=kinetic energy
!     - if NLANNORM=3 norm=squared vorticity
!     - if NLANNORM=4 norm=squared stream-function
!     - if NLANNORM=5 norm=rotational kinetic energy
!     - if NLANNORM=6 norm=analytical function (to be coded)

!*       1.1  SCALAR PRODUCT ENERGY 3D

IF((NCONF == 101.AND..NOT.LGUESS).OR.&
   &(NCONF == 131.AND..NOT.LGUESS).OR.&
 &ANY(SPREAD(NCONF,1,7) == (/1,301,351,401,501,601,801/))) THEN
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF(NCONF == 601) THEN
            IF(NLANNORM == 1) THEN
              SPVOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
              SPDIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
              SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/_TWO_
              SPQ(JLEV,INM)=COEQTERM*ZMFACT &
               &*( (RLVTT**2)/(RCPD*SITR) )&
               &*SIDELP(ILEV)/_TWO_
              IF (LSPO3) THEN
                SPO3(JLEV,INM)=_ZERO_
              ENDIF
            ELSEIF(NLANNORM == 2) THEN
              SPVOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
              SPDIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
              SPT(JLEV,INM)=_ZERO_
              SPQ(JLEV,INM)=_ZERO_
              IF (LSPO3) THEN
                SPO3(JLEV,INM)=_ZERO_
              ENDIF
            ELSEIF(NLANNORM == 3) THEN
              SPVOR(JLEV,INM)=-ZMFACT*SIDELP(ILEV)/_TWO_
              SPDIV(JLEV,INM)=_ZERO_
              SPT(JLEV,INM)=_ZERO_
              SPQ(JLEV,INM)=_ZERO_
              IF (LSPO3) THEN
                SPO3(JLEV,INM)=_ZERO_
              ENDIF
            ELSEIF(NLANNORM == 4) THEN
              SPVOR(JLEV,INM)=+ZMFACT*(RLAPIN(JN)**2)*SIDELP(ILEV)/_TWO_
              SPDIV(JLEV,INM)=_ZERO_
              SPT(JLEV,INM)=_ZERO_
              SPQ(JLEV,INM)=_ZERO_
              IF (LSPO3) THEN
                SPO3(JLEV,INM)=_ZERO_
              ENDIF
            ELSEIF(NLANNORM == 5) THEN
              SPVOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
              SPDIV(JLEV,INM)=_ZERO_
              SPT(JLEV,INM)=_ZERO_
              SPQ(JLEV,INM)=_ZERO_
              IF (LSPO3) THEN
                SPO3(JLEV,INM)=_ZERO_
              ENDIF
            ELSEIF(NLANNORM == 6) THEN
              SPVOR(JLEV,INM)=_ONE_
              SPDIV(JLEV,INM)=_ONE_
              SPT(JLEV,INM)=_ONE_
              SPQ(JLEV,INM)=_ONE_
              IF (LSPO3) THEN
                SPO3(JLEV,INM)=_ZERO_
              ENDIF
            ENDIF
          ELSE
            SPVOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
            SPDIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
            SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/_TWO_
            IF(NCONF == 801) THEN
              SPQ(JLEV,INM)=_ZERO_
            ELSE
              SPQ(JLEV,INM)=ZMFACT*RLVTT*SIDELP(ILEV)/ZSIQR/_TWO_
            ENDIF
            IF (LSPO3) THEN
              SPO3(JLEV,INM)=_ZERO_
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        IF(NCONF == 601) THEN
          IF(NLANNORM == 1) THEN
            SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/_TWO_
          ELSEIF(NLANNORM > 1.AND.NLANNORM <= 5) THEN
            SPSP(INM)=_ZERO_
          ELSEIF(NLANNORM == 6) THEN
            SPSP(INM)=_ONE_
          ENDIF
        ELSE
          SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/_TWO_
        ENDIF
        IF(LFORCE) SPSP(INM)=_ZERO_
      ENDDO
    ENDDO
  ENDDO
ENDIF
!*       1.2   VORTICITY EQUATION MODEL
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

IF(ANY(SPREAD(NCONF,1,6) == (/122,202,322,422,522,622/))) THEN
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        SPVOR(1,INM)=-ZMFACT*RLAPIN(JN)/_TWO_
        SPDIV(1,INM)=_ZERO_
        IF (NPSP == 1) SPSP (  INM)=_ZERO_
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       1.3   SHALLOW-WATER

IF(ANY(SPREAD(NCONF,1,7) == (/121,201,321,421,521,621,821/))) THEN
  IF(NPSCAL == 1)THEN
!        --- SCALAR PRODUCT ENERGY ---
    ZRGEO=REFGEO
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
      DO JIR=0,MIN(1,IM)
        DO JN=IM,NSMAX
          INM=NASM0(IM)+(JN-IM)*2+JIR
          SPVOR(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/_TWO_
          SPDIV(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/_TWO_
          IF (NPSP == 1) THEN
            SPSP (  INM)= ZMFACT/_TWO_
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ELSEIF(NPSCAL == 2)THEN
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
      DO JIR=0,MIN(1,IM)
        DO JN=IM,NSMAX
          INM=NASM0(IM)+(JN-IM)*2+JIR
          SPVOR(1,INM)= ZMFACT
          SPDIV(1,INM)= ZMFACT
          IF (NPSP == 1) THEN
            SPSP (  INM)= ZMFACT
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*       1.4   LINEAR GRAVITY WAVE
!           (SCALAR PRODUCT ENERGY)

IF(ANY(SPREAD(NCONF,1,6) == (/123,203,323,423,523,623/))) THEN
  ZRGEO=1.E+5_JPRB
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        SPDIV(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/_TWO_
        IF (NPSP == 1) SPSP (  INM)= ZMFACT/_TWO_
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       1.5   3-D VARIATIONAL JOB

IF(NCONF == 151.OR.(NCONF == 101.AND.LGUESS)&
               &.OR.(NCONF == 131.AND.LGUESS)) THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations

  IF (NCNTVAR == 1) THEN
    CALL SCALJGG
  ENDIF
!        COMPUTE INNER PRODUCT FOR JG - spectral space computations

  CALL SCALJGS

ENDIF

!     1.6    Kalman filter
!            -------------

IF (NCONF/100 == 3.AND.NCONF /= 351) THEN
  SPA3(:,:,:) = _ONE_
  IF (NPSP == 1) SPA2(:,:) = _ONE_
ENDIF

!      -----------------------------------------------------------

!*       2.    Initialize scalar product array.
!              --------------------------------

CALL CAININ (SCALP)

!     Overwrite SPA3-SPA2 and SPA1 to define the inner product for the Jc
!     cost function based on the digital filter.

IF(LJCDFI) THEN
  CALL SUPREPJCDFI(NULOUT)
ENDIF

!     2.1   For nconf=801, scalp multiplied by 2 to get the gradient equal to
!           the final difference field at nstep=nstop
!           J=SCALP*(Xnstop - Xref)**2 ===> GradJ = Xnstop - Xref

IF (NCONF == 801) THEN
  SCALP(:)=_TWO_*SCALP(:)
ENDIF

!*    2.2   Check positivness.

IF(NVADIM > 0) THEN
  IF(MINVAL(SCALP(:)) < _ZERO_)THEN
    CALL ABOR1('SUSCAL:SCALP NEGATIVE')
  ENDIF
ENDIF

!*    2.3   Precalculate SQRT of SCALP

!OCL NOALIAS
SCALPSQRT(:) = SQRT(SCALP(:))

!*    2.3   Get the SCALP for the wavelet Jb control variable

IF (LJBWAVELET) THEN
  DO JSCALE=1,N_WAVELET_SCALES+1
    CALL CAIN (SCALPSQRT)
    CALL CAININ (SCALPSQRT_DV,JSCALE)
  ENDDO
  SCALP_DV%local(:) = SCALPSQRT_DV%local(:)**2
ELSE
  SCALP_DV = SCALP
  SCALPSQRT_DV = SCALPSQRT
ENDIF

!     2.4   Write the weight SCALP  


IF(NCONF == 601) THEN
  IF(LSCALC) THEN
    IF (LECMWF) THEN

! grib format

      IOMASTER=1
      IF(MYPROC == IOMASTER) THEN
        IRET=0
        CALL PBOPEN(IESCA,'scalw','W',IRET)
        IF(IRET /= 0) THEN
          WRITE(NULOUT,'('' >> Sub SUSCAL: PBOPEN FAILED'','' on scalw'')')
          WRITE(NULOUT,'(''                IRET='',I10)') IRET
          CALL ABOR1('SUSCAL: PBOPEN ERROR')
        ENDIF

!     Set some local sectors: set the singular vector number NSEC1(42),
!     and the ritz value NSEC1(54,55) to 0

        NSEC1(42)=0
        NSEC1(54)=0
        NSEC1(55)=0

!     Write using wrtllcz subroutine

        CALL WRTLLCZ(IESCA,SCALP)
        IRET=0
        CALL PBCLOSE(IESCA,IRET)
        IF(IRET /= 0) THEN
          WRITE(NULOUT,'('' >> Sub SUSCAL: PBSCLOSE FAILED'','' on scalw'')')
          WRITE(NULOUT,'(''                IRET='',I10)') IRET
          CALL ABOR1('SUSCAL: PBSCLOSE ERROR')
          WRITE(NULOUT,'(''                IRET='',I10)') IRET
        ENDIF
      ENDIF
    ELSE

! FA format

      WRITE(NULOUT,'('' >> Sub SUSCAL: ecriture fic FA'')')
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
              SPVOR(JLEV,INM)=SPVOR(JLEV,INM)&
               &*RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)
              SPDIV(JLEV,INM)=SPDIV(JLEV,INM)&
               &*RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CALL CAININ(ZSCAL)
      CALL WRTSV(ZSCAL,NVADIM,0)
    ENDIF
  ENDIF
ENDIF
!      -----------------------------------------------------------
9910 FORMAT(' >> Subroutine SUSCAL <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
RETURN
END SUBROUTINE SUSCAL
