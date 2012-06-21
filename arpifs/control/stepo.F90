SUBROUTINE STEPO(CDCONF)


#include "tsmbkind.h"

USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMDIM   , ONLY : NDGL     ,NFLSUR   ,NSPEC2   ,&
            &NSAUX    ,NFPSPA   ,NFPSPD   ,NFPSPB   ,NFPDYNB, NFPAUXB
USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LALLOPR  ,&
            &LCRAYPVP ,LFPOS    ,LOPDIS  ,LCANARI  ,LOBS     ,&
            &LOBSC1   ,LOBSREF  ,LNHDYN   ,LFULLIMP ,&
            &LELAM    ,LRUBC
USE YEMDIM   , ONLY : LECOBI
USE YEMCT0   , ONLY : NECRIPL  ,NECOTL
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT3   , ONLY : NSTEP
USE YOMLDDH  , ONLY : LSDDH    ,LHDVRF   ,LHDOUFG  ,LHDOUFZ  ,&
            &LHDOUFD  ,LHDOUP
USE YOMECTAB , ONLY : NTSLPT   ,NTSLOTNO
USE YOMSP    , ONLY : SPA3     ,SPAUX
USE YOMFP4   , ONLY : NDYNFPB  ,NAUXFPB
USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF
USE YOMAFPB  , ONLY : NLENAFPBL,AFPBUF
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP    ,SPDFP
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE YOMOMPDIST , ONLY : LOMPDIST
USE YOMIOS   , ONLY : NPCKFGX  ,NEXPBGX
USE GRIDPOINT_BUFFERS , ONLY : ALLOCATED_GRIDPOINT_BUFFER, &
                             & ALLOCATE_GRIDPOINT_BUFFER,  &
                             & DEALLOCATE_GRIDPOINT_BUFFER

#ifdef DOC

!**** *STEPO*  - Controls integration job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE INTEGRATION

!**   Interface.
!     ----------
!        *CALL* *STEPO(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF
!   1 : configuration of IOPACK     IO handling
!   2 : configuration of TRANSINVH  inverse Legendre transform
!   2 : configuration of ETRANSINVH inverse North/South Fourier tr. (LAM)
!   3 : configuration of TRANSINVH  inverse Fourier transform
!   3 : configuration of ETRANSINVH inverse East/West Fourier tr. (LAM)
!   4 : configuration of CPG        grid point computations   (under SCAN2M*)
!   5 : configuration of POS        post processing           (under SCAN2M*)
!   6 : configuration of OBS        comparison to observations(under SCAN2M*)
!   7 : configuration of TRANSDIRH  direct Fourier transform
!   7 : configuration of ETRANSDIRH direct East/West Fourier tr. (LAM)
!   8 : configuration of TRANSDIRH  direct Legendre transform
!   8 : configuration of ETRANSDIRH direct North/South Fourier tr. (LAM)
!   9 : configuration of SPC        spectral space computations
!   9 : configuration of ESPCH      spectral space computations (LAM)
!   9 : configuration of ESPAY/ESPAWR spectral space computations (LAM/NHS)


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    IOPACK    - IO handling
!     ----------    TRANSINVH - inverse spectral transform
!                   ETRANSINVH - inverse spectral transform (LAM)
!                   OBSM      - comparison to observations
!                   TRANSDIRH - direct spectral transform
!                   ETRANSDIRH - direct spectral transform (LAM)
!                   SPCH      - spectral space computations.
!                   ESPCH      - spectral space computations. (LAM)
!                   ESPAY/ESPAWR - spectral space computations. (LAM/NHS)
!                   SCAN2H    - interface grid-point computations
!                   SUALSPA   - allocate spectral array
!                   WRSPEC    - write out spectral arrays
!                   USER_CLOCK-timing

!        Called by CNT4 and:
!                   CACUMTND.
!                   CADAVR,CAHUCX,CAN1,CAPSCX,CAVTCX.
!                   CMACAD.
!                   CNT4AD,CNT4TL.
!                   COSJC,COSJG,COVOPOB.
!                   CVAR2,CVAR2AD,CVAR2IN,CVAR2INAD,CVARBL,CVARBLAD.
!                   EDFI3.
!                   NMDIAG,NMIJC,NNMI2AD,NNMI2TL,NNMI3,NNMI3AD,NNMI3TL.
!                   OBSIO3D.
!                   SCALJGG,SIM4D,SUECGES,SUMDFCE.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        BILL HECKLEY : 90-11-20 GRID POINT PROCESSING OF JG
!        Implantation sorties diagnostics DDH, A.Joly, 1/91
!        Mats Hamrud  : 91-04-01 IO scheme introduced
!        R. El Khatib : 92-09-16 calls to REMARK2 during integration moved
!                            to CNT4
!        J.N. Thepaut : 92-11-26 new buffer for observations.
!        D. Giard     : 94-01-24 no zonal diagnostics if nnmi iteration
!        M.Hamrud     : 93-11-18 Only one Fourier file
!        R. El Khatib : 94-04-06 Full-POS implementation
!        L. Isaksen   : 95-06-06 Reordering of spectral arrays
!        R. El Khatib : 95-08-28 Off-line reprod. for pp. on gridpoint upper air
!        MPP Group    : 95-10-01 Adapted for Message Passing
!        R. El Khatib : 95-11-21 Off-line reprod. for pp. on gridpoint upper air
!        M.Hamrud     : 95-10-30 New form for CDCONF
!        F. Bouttier  : 95-12-28 Clean calls to OBSV using config string
!        M. Fisher    : 96-05-10 use OBSV config 'AD' if L131TL=.T.
!        D. Giard     : 96-05-29 CDCONF(4)='X'
!        K. YESSAD    : 97-03    parallelisation of FULL-POS.
!        D. Dent      : 97-10    USER_CLOCK
!        R. El Khatib : 97-11-27 Full-POS cleanups.
!        R. El Khatib : 98-01-29 subroutine PRESPFPOS ; cleanup fpos in-line
!        R. El Khatib : 99-01-27 unconditional allocation of GDFPBUF
!        A. Horanyi   : 99-06-23 correcting conditions for calling OBSV in SM
!        M.Hamrud     : 00-10-25 implementation of transform package
!        R. El Khatib : 00-04-10 GDFPBUF allocated here only if SM
!        R. El Khatib : 00-07-31 reorganize fullpos conf. (5:5)
!        R. El Khatib : 00-12-22 cleaning conf. (9:9)
!        R. El Khatib : 01-04-10 More cleaning conf. (9:9)
!        C. Fischer   : 01-03-14 merge Aladin with Arp/IFS version
!        G. Radnoti   : 01-03-15 Aladin spectral transform package
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IJUM

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFGAT, LLHFP, LLVPP, LLCPL

!     LOCAL REAL SCALARS
REAL_B :: ZCT, ZJUM, ZVT, ZWT


INTERFACE
#include "user_clock.h"
END INTERFACE

CHARACTER*9 CDCONF

INTEGER_M, EXTERNAL :: GETHWM
LOGICAL,SAVE :: LLRESP=.FALSE.

!      -----------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

CALL USER_CLOCK(PELAPSED_TIME=ZWT,PTOTAL_CP=ZCT,PVECTOR_CP=ZVT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
IF(NCONF/100 /= 3)THEN
  ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
  IJUM=NINT(MAX(ZJUM/100._JPRB,_ONE_))
  IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0.OR.NCONF == 1)THEN
    IF(LCRAYPVP) THEN
      WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO   '',A9,4F8.3)')&
       &NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT
    ELSE
      WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO   '',A9,4F8.3,I12)')&
       &NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT,GETHWM()
    ENDIF
  ENDIF
ENDIF

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPO   ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
ENDIF

LLVPP=(CDCONF(5:5) == 'B').OR.(CDCONF(5:5) == 'H')&
  &.OR.(CDCONF(5:5) == 'V').OR.(CDCONF(5:5) == 'T')&
  &.OR.(CDCONF(5:5) == 'S').OR.(CDCONF(5:5) == 'M')&
  &.OR.(CDCONF(5:5) == 'Z').OR.(CDCONF(5:5) == 'E')
LLHFP=(CDCONF(5:5) == 'A').OR.(CDCONF(5:5) == 'I')
LLFGAT=(NCONF == 1).AND.(NSTOP <= 1).AND.(NTSLOTNO > 1).AND.LOBSC1

!        0.1   Define configurations for coupling LBC in LAM

LLCPL = (LELAM.AND.LECOBI.AND.NECRIPL == 1.AND.&
        &.NOT.(LRUBC.AND.CDCONF(9:9) /= 'T')) .AND.&
        &((CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.&
        &CDCONF(6:6) == '1').AND.CDCONF(5:5) == '0') .AND.&
        &(NCONF/100 == 0.OR.NCONF/100 == 2.OR.&
         &NCONF/100 == 7.OR.NCONF == 801.OR.&
         &(NECOTL < 0.AND.(NCONF == 401.OR.&
         &NCONF == 501.OR.NCONF == 601)))

!     ------------------------------------------------------------------

!*       1.    IO (TRAJECTORY,POST-PROC.,RESTART)
!              ----------------------------------

IF(CDCONF(1:1) /= '0')THEN
  CALL IOPACK(CDCONF(1:1))
ENDIF

IF (ALLOCATED(SPAUX)) THEN
  DEALLOCATE(SPAUX)
  IF (LALLOPR) WRITE(NULOUT,9991) 'SPAUX    '
ENDIF
IF (ALLOCATED(GDFPBUF)) THEN
  DEALLOCATE(GDFPBUF)
  IF (LALLOPR) WRITE(NULOUT,9991) 'GDFPBUF  '
ENDIF

!     Prepare for post-processing
IF (LFPOS.OR.LLVPP.OR.LLRESP) THEN
  CALL PRESPFPOS(CDCONF(2:2),LLVPP,LLHFP,LLRESP)
ENDIF

!     ------------------------------------------------------------------

!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF (ALLOCATED(SPBFP).AND.(CDCONF(2:2) /= 'P')) THEN
  DEALLOCATE (SPBFP)
  IF (LALLOPR) WRITE(NULOUT,9991) 'SPBFP    '
ENDIF
IF (ALLOCATED(SPAFP).AND.(CDCONF(2:2) /= 'P')) THEN
  DEALLOCATE (SPAFP)
  IF (LALLOPR) WRITE(NULOUT,9991) 'SPAFP    '
ENDIF

IF(CDCONF(2:2) /= '0') THEN
  IF (LELAM) THEN
    CALL ETRANSINVH(CDCONF)
  ELSE
    CALL TRANSINVH(CDCONF)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF(CDCONF(3:7) /= '00000') THEN

  IF(ALLOCATED(SPBFP)) THEN
    DEALLOCATE(SPBFP)
    IF (LALLOPR) WRITE(NULOUT,9991) 'SPBFP    '
  ENDIF
  IF(ALLOCATED(SPAFP)) THEN
    DEALLOCATE(SPAFP)
    IF (LALLOPR) WRITE(NULOUT,9991) 'SPAFP    '
  ENDIF

  IF((NCONF == 1).AND.(ALLOCATED(SPA3)).AND..NOT.LLFGAT.AND..NOT.LOMPDIST) THEN
    DEALLOCATE(SPA3)
    IF (LALLOPR) WRITE(NULOUT,9991) 'SPA3     '
  ENDIF

  IF (LLVPP) THEN
    IF (.NOT.ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF)) THEN
      CALL ALLOCATE_GRIDPOINT_BUFFER ('GAUXBUF',GAUXBUF,NFPAUXB,&
                                    & NPCKFGX,NEXPBGX)
    ENDIF
    IF (CDCONF(5:5) == 'Z'.OR.CDCONF(5:5) == 'E') THEN
      IF (NFPDYNB < NDYNFPB) THEN
        CALL ABOR1('OVERFLOW IS EXPECTED ON GDFPBUF !')
      ENDIF
    ENDIF
  ENDIF
  IF (LLHFP) THEN
    IF (NFPDYNB < NDYNFPB) THEN
      CALL ABOR1('OVERFLOW IS EXPECTED ON GDFPBUF !')
    ENDIF
    IF (CDCONF(5:5) == 'I') THEN
      IF (NLENAFPBL > 0.AND..NOT.ALLOCATED(AFPBUF)) THEN
        ALLOCATE(AFPBUF(NLENAFPBL))
        IF (LALLOPR) WRITE(NULOUT,9990) 'AFPBUF   ',&
         &SIZE(AFPBUF),SHAPE(AFPBUF)
      ENDIF
    ENDIF
  ENDIF

  CALL SCAN2H(CDCONF)

  IF (LLHFP.AND.ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF)) THEN
    CALL DEALLOCATE_GRIDPOINT_BUFFER(GAUXBUF)
    IF (LALLOPR) WRITE(NULOUT,9991) 'GAUXBUF  '
  ENDIF
  IF (CDCONF(5:5) == 'Z'.OR.CDCONF(5:5) == 'E') THEN
    IF (NLENAFPBL > 0) THEN
      DEALLOCATE(AFPBUF)
      IF (LALLOPR) WRITE(NULOUT,9991) 'AFPBUF  '
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

IF(LOBS.AND.(CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'V')&
       &.AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL)&
       &.AND..NOT.((LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))))) THEN

!       Decide on whether to do direct and/or adjoint Jo computations
  IF (LCANARI) THEN
    CALL OBSV('DI')
  ELSEIF (LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))) THEN
    CALL OBSV('DI')
  ELSEIF ((NCONF == 101).OR.(NCONF == 151)) THEN
    CALL OBSV('DA')
  ELSEIF ((NCONF == 131).AND..NOT.LOBSREF) THEN
    IF (L131TL) THEN
      CALL OBSVAD
    ELSE
      IF (.NOT.LOBSTL) THEN
        CALL OBSV('DA')
      ELSE
        CALL ABOR1('STEPO ERROR : TL OBS OPER NEEDS TL MODEL')
      ENDIF
    ENDIF
  ELSE
    CALL ABOR1('STEPO ERROR : UNKNOWN WAY TO USE OBSERVATIONS')
  ENDIF

  IF(.NOT.LCANARI) THEN
    CALL UPDOBS(NTSLOTNO)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    DIAGNOSTICS.
!              ------------

IF (CDCONF(4:4) /= '0') THEN

IF(.NOT.LFULLIMP)THEN
  IF (NCONF == 1.AND.CDCONF(4:4) /= 'E'.AND.CDCONF(4:4) /= 'M'&
   &.AND.CDCONF(4:4) /= 'X')&
   &THEN
    CALL ZODIA
    IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) THEN
      CALL POSDDH
    ENDIF
    IF ( LSDDH .AND. LHDVRF ) THEN
      CALL CPCUVDH
    ENDIF
  ENDIF
ELSE
  IF (NCONF == 1.AND.CDCONF(4:4) == 'T') THEN
    CALL ZODIA
    IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) THEN
      CALL POSDDH
    ENDIF
    IF ( LSDDH .AND. LHDVRF ) THEN
      CALL CPCUVDH
    ENDIF
  ENDIF
ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(8:8) /= '0')THEN
  IF (CDCONF(8:8) == 'P')THEN
    IF(.NOT.ALLOCATED(SPAFP)) THEN
      ALLOCATE(SPAFP(NFPSPA,NSPEC2))
      IF (LALLOPR) WRITE(NULOUT,9990) 'SPAFP    ',SIZE(SPAFP),SHAPE(SPAFP)
    ENDIF
    IF(.NOT.ALLOCATED(SPDFP)) THEN
      ALLOCATE(SPDFP(NFPSPD,NSPEC2))
      IF (LALLOPR) WRITE(NULOUT,9990) 'SPDFP    ',SIZE(SPDFP),SHAPE(SPDFP)
    ENDIF
  ELSE
    IF(NCONF == 1.AND..NOT.ALLOCATED(SPA3)) THEN
      CALL SUALSPA
    ENDIF
    IF (CDCONF(8:8) == 'B' .OR. CDCONF(8:8) == 'C') THEN
      IF(.NOT.ALLOCATED(SPAUX)) THEN
        ALLOCATE(SPAUX(NFLSUR,NSPEC2,NSAUX))
        IF (LALLOPR) WRITE(NULOUT,9990) 'SPAUX    ',SIZE(SPAUX),SHAPE(SPAUX)
      ENDIF
    ENDIF
  ENDIF

  IF (LELAM) THEN
    CALL ETRANSDIRH(CDCONF,LLCPL)
  ELSE
    CALL TRANSDIRH(CDCONF)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF (CDCONF(9:9) /= '0') THEN

  IF (CDCONF(9:9) == 'P') THEN
    IF (NFPSPB > 0.AND..NOT.ALLOCATED(SPBFP)) THEN
      ALLOCATE(SPBFP(NFPSPB,NSPEC2))
      IF (LALLOPR) WRITE(NULOUT,9990) 'SPBFP    ',SIZE(SPBFP),SHAPE(SPBFP)
    ENDIF
  ENDIF
  IF (CDCONF(9:9) /= 'P') THEN
!*      iteration of S.-I. solver if required
    IF (NSITER > 0.AND.LNHDYN) THEN
      IF (NCURRENT_ITER == 0) THEN
        IF (LELAM) THEN
          CALL ESPAWR
        ELSE
          CALL ABOR1('STEPO : ESPAWR NOT FOR ARPEGE/IFS')
        ENDIF
      ELSEIF (NCURRENT_ITER /= 0) THEN
        IF (LELAM) THEN
          CALL ESPAY(CDCONF(9:9))
        ELSE
          CALL ABOR1('STEPO : ESPAY NOT FOR ARPEGE/IFS')
        ENDIF
      ENDIF
    ENDIF
  ENDIF
!*      standard spectral computations
  IF (LELAM) THEN
    CALL ESPCH(CDCONF(9:9))
  ELSE
    CALL SPCH(CDCONF(9:9))
  ENDIF
  

  IF (ALLOCATED(SPDFP)) THEN
    DEALLOCATE (SPDFP)
    IF (LALLOPR) WRITE(NULOUT,9991) 'SPDFP    '
  ENDIF

ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE STEPO
