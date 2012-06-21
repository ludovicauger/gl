SUBROUTINE CALL_SL( &
 ! --- INPUT ------------------------------------------------------------------
 & LDFULLIMP,CDCONF &
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 &,KVSEPC,KVSEPL &
 &,PB1,PB2,PB2AUX &
 ! --- OUTPUT -----------------------------------------------------------------
 &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
 &,PUB9,PVB9,PTB9,PQB9 &
 &,PUD9,PVD9,PTD9,PQD9,PLD9,PID9,PAD9 &
 ! --- INPUT-TEST -------------------------------------------------------------
 &,CDLOCK)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LSLAG    ,LRPLANE  ,NPROC  ,LNHDYN
USE YOMCT3   , ONLY : NSTEP
USE YOMCT2   , ONLY : NSTOP2
USE YOMGC    , ONLY : GEMU     ,GECLO    ,GESLO  ,GM       ,OROG     ,&
            &OROGL    ,OROGM    ,&
            &GNORDL   ,GNORDM   ,GSQM2    ,GOMVRL   ,GOMVRM
USE YOMSC2   , ONLY : NSLB1    ,NFLDSLB2  ,NSLWIDE   ,NFLDSLB1
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,NGPTOT
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPROMVC  ,NPROMNH  ,&
            &NGPBLKS
USE YOMSLPHY , ONLY : LSLPHY
USE YOMDYN   , ONLY : RCORDIF, RCMSLP0
USE YOMDYNA  , ONLY : LGWADV
USE YOMCST   , ONLY : RD
USE YOMSTA   , ONLY : RTSUR
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,&
            &MSLB1Q9  ,MSLB1O39 ,MSLB1L9  ,MSLB1I9  ,MSLB1A9  ,&
            &MSLB1SV9 ,MSLB1PD9 ,MSLB1VD9 ,MSLB1Y9  ,MSLB1UR0 ,&
            &MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,MSLB1U0  ,&
            &MSLB1V0  ,MSLB1T0  ,MSLB1PD0 ,MSLB1VD0 ,&
            &MSLB1C9  ,MSLB1SP9 ,MSLB1SP0 ,&
            &MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1QP9 ,MSLB1LP9 ,&
            &MSLB1IP9 ,MSLB1AP9 ,MSLB1O3P9,MSLB1RSSA9,RPARSL1 ,&
            &MSLB1PCU9 ,MSLB1PCV9 ,MSLB1PCT9  ,&
            &MSLB1PCPD9 ,MSLB1PCVD9 ,MSLB1PCSP9 
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2PD1 ,&
            &MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,&
            &MSLB2URL ,MSLB2VRL ,MSLB2WRL ,MSLB2VCVWEI,&
            &MSLB2PCU1 ,MSLB2PCV1 ,MSLB2PCT1  ,&
            &MSLB2PCPD1 ,MSLB2PCVD1 ,MSLB2PCSP1 ,&
            &MSLB2VDSI
USE YOMMP    , ONLY : NASLB1    ,NSLPROCS  ,&
           &NSLMPBUFSZ,NSLRPT    ,NSLSPT    ,NSLSENDPOS,&
           &NSLRECVPOS,NSENDPTR  ,NRECVPTR  ,NSLCOMM   ,&
           &NSLSTA    ,NSLONL    ,NSLOFF
USE YOMMASK  , ONLY : LSLONDEM,  NFIXSFLD, LSLONDEM_ACTIVE
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMPHY2  , ONLY : TSPHY
USE YOMFIMP  , ONLY : &
          & MSLB1UVD,MSLB1VVD,MSLB1TVD,MSLB1QVD,MSLB1LVD,MSLB1IVD,MSLB1AVD, &
          & BCOR
USE YOMAUX   , ONLY : MSLB1VDAUX9, MSLB2VDAUX1, NFLDSLB2AUX

#ifdef DOC
!**** *CALL_SL* - Semi-Lagrangian Interpolation

!     Purpose.
!     --------
!           Semi-Lagrangian Interpolation

!**   Interface.
!     ----------
!        *CALL* *CALL_SL*

!        Explicit arguments :
!        --------------------
!        INPUT:
!          LDFULLIMP   - predictor/corrector activated
!          CDCONF      - conf. of work (will be needed for impl. physics)

!        INPUT/OUTPUT:
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp.)
!          KVSEPL      - vertical separation (used in SL adjoint, linear interp)
!          PB1         - SL-buffer for interpolations.
!          PB2         - SL-buf to communicate info from non lag. to lag. dyn.
!          PB2AUX      - auxiliary SL-buf to communicate info from non lag. to lag. dyn.

!        OUTPUT:
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LSLPHY=.T. only).
!          PQP9        - Interpolated quantity at O in q eqn
!                        for split physics (if LSLPHY=.T. only).
!          PO3P9       - Interpolated quantity at O in ozone eqn
!                        for split physics (if LSLPHY=.T. only).
!          PLP9        - Interpolated quantity at O in ql eqn
!                        for split physics (if LSLPHY=.T. only).
!          PIP9        - Interpolated quantity at O in qi eqn
!                        for split physics (if LSLPHY=.T. only).
!          PAP9        - Interpolated quantity at O in qa eqn
!                        for split physics (if LSLPHY=.T. only).
!          P[X]B9      - Quantity in [X]=U,V,T,q eqn
!                        to store non-linear dynamics before LAPINEB
!                        for case LFULLIMP=T.
!          P[X]D9      - Interpolated quantity at O in [X]=U,V,T,q,ql,qi,qa eqn
!                        for case LFULLIMP=T.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SCAN2MDM.

!     Author.
!     -------
!        Deborah Salmond 

!     Modifications.
!     --------------
!     Modified 00-11-07 by C. Temperton: changed call to LAPINE_TRAJ
!     Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!     Modified 01-03-16 by M. Janousek: add calls to LAM routines
!     Modified 01-06-26 by K. YESSAD:
!      - cleanings (remove useless variables),
!        update or correct some comments, especially in the context of the
!        introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!        are interpolated and no longer winds if lvercor=true).
!      - Restore options using Hermite vertical interpolations.
!     Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     Modified at ECMWF (24 -> 24R1): some local arrays become allocatable.
!     Modified 15-10-01 D.Salmond: FULLIMP mods.
!     Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!     Modified 09-2002  P.Smolikova: variable d4 in NH
!     Modified 08-2002  C. Smith : use "w" as prognostic variable in the
!      semi-lag advection of vertical divergence in the NH model.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
LOGICAL,INTENT(IN)        :: LDFULLIMP
CHARACTER*1,INTENT(IN)    :: CDCONF
! * INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT)   :: KVSEPC(NGPBLKS)
INTEGER_M,INTENT(INOUT)   :: KVSEPL(NGPBLKS)
REAL_B,INTENT(INOUT)      :: PB1(NASLB1,NFLDSLB1)
REAL_B,INTENT(INOUT)      :: PB2(NPROMA,NFLDSLB2,NGPBLKS)
REAL_B,INTENT(INOUT)      :: PB2AUX(NPROMA,NFLDSLB2AUX,NGPBLKS)
! * OUTPUT:
REAL_B,INTENT(OUT)        :: PUP9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PVP9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PTP9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PQP9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PO3P9(NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PLP9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PIP9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PAP9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PUB9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PVB9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PTB9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PQB9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PUD9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PVD9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PTD9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PQD9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PLD9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PID9 (NPROMA,NFLEVG,NGPBLKS)
REAL_B,INTENT(OUT)        :: PAD9 (NPROMA,NFLEVG,NGPBLKS)
! * INPUT-TEST:
CHARACTER*7,INTENT(IN)    :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JSTGLO, IST, IEND, IBL, IOFF, IFLDX, IFLDN, JLEV, JROF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLINC, LLSLPHY, LLDIAB, LLADNMI

! * LOCAL INTEGER ARRAYS:

! * LOCAL INTEGER ALLOCATABLE ARRAYS:
! * Indices for interpolation of full-level data.
INTEGER_M, ALLOCATABLE :: IL0 (:,:,:,:)      ! index for interpolation grid. 
INTEGER_M, ALLOCATABLE :: ILH0 (:,:,:,:)     ! 2nd index for interpolation grid.
INTEGER_M, ALLOCATABLE :: ILEV(:,:,:)        ! vertical index for interp. grid.
! * Indices for interpolation of half-level (interface) data.
INTEGER_M, ALLOCATABLE :: IL0H (:,:,:,:)     ! index for interpolation grid. 

! * LOCAL REAL SCALARS:
REAL_B :: ZBCOR, ZTSPHY

! * LOCAL REAL ARRAYS:
! * interpolated quantities arrays.
REAL_B :: ZDP9(NPROMA,NFLEVG)               ! cf. PDP9 in routine LAPINEB.
REAL_B :: ZU9 (NPROMA,NFLEVG)               ! cf. PU9 in routine LAPINEB.
REAL_B :: ZV9 (NPROMA,NFLEVG)               ! cf. PV9 in routine LAPINEB.
REAL_B :: ZT9 (NPROMA,NFLEVG)               ! cf. PT9 in routine LAPINEB.
REAL_B :: ZQ9 (NPROMA,NFLEVG)               ! cf. PQ9 in routine LAPINEB.
REAL_B :: ZO39(NPROMA,NFLEVG)               ! cf. PO3T9 in routine LAPINEB.
REAL_B :: ZL9 (NPROMA,NFLEVG)               ! cf. PL9 in routine LAPINEB.
REAL_B :: ZI9 (NPROMA,NFLEVG)               ! cf. PI9 in routine LAPINEB.
REAL_B :: ZA9 (NPROMA,NFLEVG)               ! cf. PA9 in routine LAPINEB.
REAL_B :: ZC9 (NPROMA,NFLEVG)               ! cf. PC9 in routine LAPINEB.
REAL_B :: ZUF (NPROMA,NFLEVG,NGPBLKS)       ! cf. PUF in routine LAPINEA.
REAL_B :: ZVF (NPROMA,NFLEVG,NGPBLKS)       ! cf. PVF in routine LAPINEA.
! * weights, interpolation grid, geometry.
REAL_B :: ZQX(NPROMA,NFLEVG)                ! cf. PQX in routine LAPINEB.
REAL_B :: ZQY(NPROMA,NFLEVG)                ! cf. PQY in routine LAPINEB.
REAL_B :: ZR(NPROMA,NFLEVG)                 ! cf. PR in routine LAPINEB.
REAL_B :: ZS(NPROMA,NFLEVG)                 ! cf. PS in routine LAPINEB.
REAL_B :: ZVDERW(NPROMA,NFLEVG,2,2,NGPBLKS) ! cf. PVDERW in routine LAPINEB.
REAL_B :: ZHVW(NPROMA,NFLEVG,4,NGPBLKS)     ! cf. PHVW in routine LAPINEB.

! * LOCAL REAL ALLOCATABLE ARRAYS:
! * Interpolation weights and indices for interpolation of layer quantities
REAL_B, ALLOCATABLE :: ZDLO(:,:,:,:)        ! cf. PDLO in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZDLAT(:,:,:)         ! cf. PDLAT in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZCLA(:,:,:,:)        ! cf. PCLA in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZDVER(:,:,:)         ! cf. PDVER in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZVINTW(:,:,:,:)      ! cf. PVINTW in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZCOSCO(:,:,:)        ! cf. PCOSCO in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZSINLA(:,:,:)        ! cf. PSINLA in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZSINCO(:,:,:)        ! cf. PSINCO in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZCOPHI(:,:,:)        ! cf. PCOPHI in routine LAPINEB.
! * Interpolation weights and indices for interpolation of interlayer quantities
REAL_B, ALLOCATABLE :: ZDLOH(:,:,:,:)       ! cf. PDLOH in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZDLATH(:,:,:)        ! cf. PDLATH in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZCLAH(:,:,:,:)       ! cf. PCLAH in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZDVERH(:,:,:)        ! cf. PDVERH in routine LAPINEB.
REAL_B, ALLOCATABLE :: ZVINTWH(:,:,:,:)     ! cf. PVINTWH in routine LAPINEB.


!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CALL_SL') CALL ABOR1('CALL_SL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       0.    PRELIMINAR ALLOCATIONS.
!              -----------------------

ALLOCATE(ZDLO(NPROMA,NFLEVG,0:3,NGPBLKS))
ALLOCATE(IL0(NPROMA,NFLEVG,0:3,NGPBLKS))
ALLOCATE(ILH0(NPROMA,NFLEVG,0:3,NGPBLKS))
ALLOCATE(ZDLAT(NPROMA,NFLEVG,NGPBLKS))
ALLOCATE(ZCLA(NPROMA,NFLEVG,2:4,NGPBLKS))
ALLOCATE(ILEV(NPROMA,NFLEVG,NGPBLKS))
ALLOCATE(ZDVER(NPROMA,NFLEVG,NGPBLKS))
ALLOCATE(ZVINTW(NPROMA,NFLEVG,2:4,NGPBLKS))
ALLOCATE(ZCOSCO(NPROMA,NFLEVG,NGPBLKS))
ALLOCATE(ZSINLA(NPROMA,NFLEVG,NGPBLKS))
ALLOCATE(ZSINCO(NPROMA,NFLEVG,NGPBLKS))
ALLOCATE(ZCOPHI(NPROMA,NFLEVG,NGPBLKS))

! * Allocate weights and indices arrays for half-level interp.
IF ( LNHDYN.AND.LGWADV ) THEN
  ALLOCATE(ZDLOH(NPROMA,0:NFLEVG,0:3,NGPBLKS))
  ALLOCATE(IL0H(NPROMA,0:NFLEVG,0:3,NGPBLKS))
  ALLOCATE(ZDLATH(NPROMA,0:NFLEVG,NGPBLKS))
  ALLOCATE(ZCLAH(NPROMA,0:NFLEVG,2:4,NGPBLKS))
  ALLOCATE(ZDVERH(NPROMA,0:NFLEVG,NGPBLKS))
  ALLOCATE(ZVINTWH(NPROMA,0:NFLEVG,2:4,NGPBLKS))
ENDIF

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS.
!              ---------------------------

IF (LDFULLIMP) ZBCOR=_ONE_/BCOR

! * Adiabatic NNMI iteration
LLADNMI = CDCONF == 'E' .OR. CDCONF == 'F'

! * Lagged physics is called.
LLDIAB = (LMPHYS.OR.LEPHYS) .AND. LAGPHY
LLSLPHY = LSLPHY.AND.LLDIAB.AND.LSLAG.AND..NOT.LLADNMI
LLINC=.FALSE.

! * Define a always non-zero ZTSPHY to avoid to divide by zero when
!   testing the model with a timestep equal to zero.
IF (TSPHY == 0._JPRB) THEN
  ZTSPHY=1.E-14_JPRB
ELSE
  ZTSPHY=TSPHY
ENDIF

!     ------------------------------------------------------------------

!*       2.    FIRST PART OF PROCESSOR COMMUNICATIONS WHEN NEEDED.
!              ---------------------------------------------------

CALL GSTATS(8,2)
CALL GSTATS(51,0)

IF (NPROC > 1) THEN

  IF(LSLONDEM)THEN
    LSLONDEM_ACTIVE=.TRUE.
    NFIXSFLD(1)=MSLB1UR0
    NFIXSFLD(2)=MSLB1WR0+NFLEVG+1
  ENDIF

  IF (LSLONDEM_ACTIVE) THEN
    CALL SLCOMM1(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
     &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
     &NFLDSLB1,LLINC,PB1)
  ELSE
    CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
     &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
     &NFLDSLB1,LLINC,PB1)
  ENDIF

ENDIF

IF (.NOT.LRPLANE) THEN
  IF (LSLONDEM_ACTIVE) THEN
    CALL SLEXTPOL1(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
     &NFLDSLB1,PB1,RPARSL1)
  ELSE
    CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
     &NFLDSLB1,PB1,RPARSL1)
  ENDIF
ELSE
  IF (LSLONDEM_ACTIVE) THEN
    CALL ESLEXTPOL1(NASLB1,NFLDSLB1,PB1)
  ELSE
    CALL ESLEXTPOL (NASLB1,NFLDSLB1,PB1)
  ENDIF
ENDIF

CALL GSTATS(51,1)
CALL GSTATS(37,0)

!     ------------------------------------------------------------------

!*       3.    SL-TRAJECTORY RESEARCH, WEIGHTS AND INTERP. GRID CALCULATION.
!              -------------------------------------------------------------

IFLDN=0
IFLDX=NFLDSLB1-1

CALL GSTATS(1004,0)
!$OMP PARALLEL PRIVATE(JSTGLO,IST,IEND,IBL,IOFF,ZQX,ZQY,ZR,ZS)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JSTGLO=1,NGPTOT,NPROMA
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IBL=(JSTGLO-1)/NPROMA+1
  IOFF=JSTGLO

  CALL LAPINEA( &
   ! --- INPUT ----------------------------------------------------------------
   & IST,IEND,NASLB1,NPROMA &
   &,IFLDN,IFLDX,NSLB1 &
   &,RCOLON(IOFF),RSILON(IOFF),GM(IOFF),GEMU(IOFF),GSQM2(IOFF) &
   &,GECLO(IOFF),GESLO(IOFF),GNORDL(IOFF),GNORDM(IOFF) &
   &,RINDX(IOFF),RINDY(IOFF) &
   &,PB1(1,MSLB1UR0)  ,PB1(1,MSLB1VR0)   ,PB1(1,MSLB1WR0)&
   &,PB2(1,MSLB2URL,IBL),PB2(1,MSLB2VRL,IBL) ,PB2(1,MSLB2WRL,IBL)&
   ! --- INPUT/OUTPUT ---------------------------------------------------------
   &,KVSEPC(IBL),KVSEPL(IBL) &
   ! --- OUTPUT ---------------------------------------------------------------
   &,ZQX,ZQY,ZR,ZS &
   &,ZUF(1,1,IBL),ZVF(1,1,IBL) &
   &,IL0(1,1,0,IBL),ILH0(1,1,0,IBL),ZDLO(1,1,0,IBL) &
   &,ZDLAT(1,1,IBL),ZCLA(1,1,2,IBL),ILEV(1,1,IBL),ZDVER(1,1,IBL) &
   &,ZVINTW(1,1,2,IBL) &
   &,IL0H(1,0,0,IBL),ZDLOH(1,0,0,IBL) &
   &,ZDLATH(1,0,IBL),ZCLAH(1,0,2,IBL),ZDVERH(1,0,IBL) &
   &,ZVINTWH(1,0,2,IBL) &
   &,ZCOSCO(1,1,IBL),ZSINCO(1,1,IBL),ZCOPHI(1,1,IBL),ZSINLA(1,1,IBL) &
   &,ZVDERW(1,1,1,1,IBL),ZHVW(1,1,1,IBL) &
   ! --- INPUT-TEST -----------------------------------------------------------
   &,'LAPINEA')

ENDDO

!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1004,1)

!     ------------------------------------------------------------------

!*       4.    SECOND PART OF PROCESSOR COMMUNICATIONS WHEN NEEDED.
!              ----------------------------------------------------

IF (NPROC > 1 .AND. LSLONDEM_ACTIVE) THEN

  LLINC=.FALSE.
  CALL GSTATS(37,2)
  CALL GSTATS(89,0)

  CALL SLCOMM2(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
   &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
   &NFLDSLB1,LLINC,PB1)

  CALL GSTATS(89,1)
  CALL GSTATS(37,3)

  IF (.NOT.LRPLANE) THEN
    CALL SLEXTPOL2(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
     &NFLDSLB1,PB1,RPARSL1)
  ELSE
    CALL ESLEXTPOL2(NASLB1,NFLDSLB1,PB1)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    INTERPOLATIONS.
!              ---------------

IFLDN=0

CALL GSTATS(1005,0)
!$OMP PARALLEL PRIVATE(JSTGLO,IST,IEND,IBL,IOFF,&
!$OMP& ZQX,ZQY,ZR,ZS,ZDP9,ZU9,ZV9,ZT9,ZQ9,&
!$OMP& ZO39,ZL9,ZI9,ZA9,ZC9)

!$OMP DO SCHEDULE(DYNAMIC,1)
DO JSTGLO=1,NGPTOT,NPROMA
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IBL=(JSTGLO-1)/NPROMA+1
  IOFF=JSTGLO

  IF(.NOT.LDFULLIMP)THEN

    CALL LAPINEB( &
      ! --- INPUT -------------------------------------------------------------
      & CDCONF,LDFULLIMP &
      &,IST,IEND,NASLB1,NPROMA,NPROMVC,IFLDN,IFLDX &
      &,NSLB1,LLSLPHY &
      &,RCOLON(IOFF),RSILON(IOFF),GM(IOFF),GEMU(IOFF) &
      &,GSQM2(IOFF),GECLO(IOFF),GESLO(IOFF) &
      &,GNORDL(IOFF),GNORDM(IOFF),GOMVRL(IOFF),GOMVRM(IOFF) &
      &,RINDX(IOFF),RINDY(IOFF) &
      &,OROGL(IOFF),OROGM(IOFF) &
      &,IL0(1,1,0,IBL),ILH0(1,1,0,IBL),ZDLO(1,1,0,IBL) &
      &,ZDLAT(1,1,IBL),ZCLA(1,1,2,IBL),ILEV(1,1,IBL),ZDVER(1,1,IBL) &
      &,ZVINTW(1,1,2,IBL) &
      &,ZVDERW(1,1,1,1,IBL),ZHVW(1,1,1,IBL) &
      &,IL0H(1,0,0,IBL),ZDLOH(1,0,0,IBL) &
      &,ZDLATH(1,0,IBL),ZCLAH(1,0,2,IBL),ZDVERH(1,0,IBL) &
      &,ZVINTWH(1,0,2,IBL) &
      &,PB2(1,MSLB2VCVWEI,IBL) &
      &,PB1(1,MSLB1UR9),PB1(1,MSLB1VR9) &
      &,PB1(1,MSLB1SP9) &
      &,PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9) &
      &,PB1(1,MSLB1Q9) &
      &,PB1(1,MSLB1O39),PB1(1,MSLB1L9),PB1(1,MSLB1I9),PB1(1,MSLB1A9) &
      &,PB1(1,MSLB1SV9),PB1(1,MSLB1C9),PB1(1,MSLB1VD9) &
      &,PB1(1,MSLB1VDAUX9),PB1(1,MSLB1PD9),PB1(1,MSLB1Y9) &
      !------ PC_NOTR iterative scheme arrays  (jv, 03/2002) --
      &,PB1(1,MSLB1PCU9) , PB1(1,MSLB1PCV9) , PB1(1,MSLB1PCT9) &
      &,PB1(1,MSLB1PCPD9), PB1(1,MSLB1PCVD9), PB1(1,MSLB1PCSP9) &
      !--------------------------------------------------------
      &,PB1(1,MSLB1RSSA9) &
      &,PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0) &
      &,PB1(1,MSLB1VD0),PB1(1,MSLB1PD0) &
      &,PB1(1,MSLB1UP9),PB1(1,MSLB1VP9),PB1(1,MSLB1TP9),PB1(1,MSLB1QP9) &
      &,PB1(1,MSLB1O3P9),PB1(1,MSLB1LP9),PB1(1,MSLB1IP9),PB1(1,MSLB1AP9) &
      &,ZUF(1,1,IBL),ZVF(1,1,IBL) &
      ! --- INPUT/OUTPUT ------------------------------------------------------
      &,KVSEPC(IBL),KVSEPL(IBL) &
      &,ZCOSCO(1,1,IBL),ZSINCO(1,1,IBL),ZSINLA(1,1,IBL),ZCOPHI(1,1,IBL) &
      &,PB2(1,MSLB2U1,IBL),PB2(1,MSLB2V1,IBL) &
      &,PB2(1,MSLB2T1,IBL),PB2(1,MSLB2Q1,IBL) &
      &,PB2(1,MSLB2O31,IBL),PB2(1,MSLB2L1,IBL) &
      &,PB2(1,MSLB2I1,IBL),PB2(1,MSLB2A1,IBL),PB2(1,MSLB2SV1,IBL) &
      &,PB2(1,MSLB2VD1,IBL),PB2AUX(1,MSLB2VDAUX1,IBL),PB2(1,MSLB2PD1,IBL) &
      &,PB2(1,MSLB2SP1,IBL) &
      &,PB2(1,MSLB2Y1,IBL) &
      !------ PC_NOTR iterative scheme arrays  (jv, 03/2002) --
      &,PB2(1,MSLB2PCU1,IBL) , PB2(1,MSLB2PCV1,IBL) , PB2(1,MSLB2PCT1,IBL) &
      &,PB2(1,MSLB2PCPD1,IBL), PB2(1,MSLB2PCVD1,IBL), PB2(1,MSLB2PCSP1,IBL) &
      !--------------------------------------------------------
      &,PB2(1,MSLB2VDSI,IBL) &
      ! --- OUTPUT ------------------------------------------------------------
      &,ZQX,ZQY &
      &,ZDP9,ZU9,ZV9,ZT9,ZQ9 &
      &,ZO39,ZL9,ZI9,ZA9,ZC9 &
      &,PUP9(1,1,IBL),PVP9(1,1,IBL),PTP9(1,1,IBL),PQP9(1,1,IBL) &
      &,PO3P9(1,1,IBL),PLP9(1,1,IBL),PIP9(1,1,IBL),PAP9(1,1,IBL) &
      ! --- INPUT-TEST --------------------------------------------------------
      &,'LAPINEB')

  ELSE

!   * store non-linear dynamics before call to LAPINEB.

    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PUB9(JROF,JLEV,IBL)=ZBCOR*PB2(JROF,MSLB2U1+JLEV-1,IBL)/ZTSPHY
        PVB9(JROF,JLEV,IBL)=ZBCOR*PB2(JROF,MSLB2V1+JLEV-1,IBL)/ZTSPHY
        PTB9(JROF,JLEV,IBL)=ZBCOR*(PB2(JROF,MSLB2T1+JLEV-1,IBL)+ &
         &RCORDIF(JLEV)*(RCMSLP0/(RD*RTSUR))*OROG(JROF+IOFF-1))/ZTSPHY
        PQB9(JROF,JLEV,IBL)=ZBCOR*PB2(JROF,MSLB2Q1+JLEV-1,IBL)/ZTSPHY
      ENDDO
    ENDDO

    CALL LAPINEB( &
      ! --- INPUT -------------------------------------------------------------
      & CDCONF,LDFULLIMP &
      &,IST,IEND,NASLB1,NPROMA,NPROMVC,IFLDN,IFLDX &
      &,NSLB1,LLSLPHY &
      &,RCOLON(IOFF),RSILON(IOFF),GM(IOFF),GEMU(IOFF) &
      &,GSQM2(IOFF),GECLO(IOFF),GESLO(IOFF) &
      &,GNORDL(IOFF),GNORDM(IOFF),GOMVRL(IOFF),GOMVRM(IOFF) &
      &,RINDX(IOFF),RINDY(IOFF) &
      &,OROGL(IOFF),OROGM(IOFF) &
      &,IL0(1,1,0,IBL),ILH0(1,1,0,IBL),ZDLO(1,1,0,IBL) &
      &,ZDLAT(1,1,IBL),ZCLA(1,1,2,IBL),ILEV(1,1,IBL),ZDVER(1,1,IBL) &
      &,ZVINTW(1,1,2,IBL) &
      &,ZVDERW(1,1,1,1,IBL),ZHVW(1,1,1,IBL) &
      &,IL0H(1,0,0,IBL),ZDLOH(1,0,0,IBL) &
      &,ZDLATH(1,0,IBL),ZCLAH(1,0,2,IBL),ZDVERH(1,0,IBL) &
      &,ZVINTWH(1,0,2,IBL) &
      &,PB2(1,MSLB2VCVWEI,IBL) &
      &,PB1(1,MSLB1UR9),PB1(1,MSLB1VR9) &
      &,PB1(1,MSLB1SP9) &
      &,PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9) &
      &,PB1(1,MSLB1Q9) &
      &,PB1(1,MSLB1O39),PB1(1,MSLB1L9),PB1(1,MSLB1I9),PB1(1,MSLB1A9) &
      &,PB1(1,MSLB1SV9),PB1(1,MSLB1C9),PB1(1,MSLB1VD9) &
      &,PB1(1,MSLB1VDAUX9),PB1(1,MSLB1PD9),PB1(1,MSLB1Y9) &
      !------ PC_NOTR iterative scheme arrays  (jv, 03/2002) --
      &,PB1(1,MSLB1PCU9) , PB1(1,MSLB1PCV9) , PB1(1,MSLB1PCT9) &
      &,PB1(1,MSLB1PCPD9), PB1(1,MSLB1PCVD9), PB1(1,MSLB1PCSP9) &
      !--------------------------------------------------------
      &,PB1(1,MSLB1RSSA9) &
      &,PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0) &
      &,PB1(1,MSLB1VD0),PB1(1,MSLB1PD0) &
      &,PB1(1,MSLB1UVD),PB1(1,MSLB1VVD),PB1(1,MSLB1TVD),PB1(1,MSLB1QVD) &
      &,PB1(1,MSLB1O3P9),PB1(1,MSLB1LVD),PB1(1,MSLB1IVD),PB1(1,MSLB1AVD) &
      &,ZUF(1,1,IBL),ZVF(1,1,IBL) &
      ! --- INPUT/OUTPUT ------------------------------------------------------
      &,KVSEPC(IBL),KVSEPL(IBL) &
      &,ZCOSCO(1,1,IBL),ZSINCO(1,1,IBL),ZSINLA(1,1,IBL),ZCOPHI(1,1,IBL) &
      &,PB2(1,MSLB2U1,IBL),PB2(1,MSLB2V1,IBL) &
      &,PB2(1,MSLB2T1,IBL),PB2(1,MSLB2Q1,IBL) &
      &,PB2(1,MSLB2O31,IBL),PB2(1,MSLB2L1,IBL) &
      &,PB2(1,MSLB2I1,IBL),PB2(1,MSLB2A1,IBL),PB2(1,MSLB2SV1,IBL) &
      &,PB2(1,MSLB2VD1,IBL),PB2AUX(1,MSLB2VDAUX1,IBL),PB2(1,MSLB2PD1,IBL) &
      &,PB2(1,MSLB2SP1,IBL) &
      &,PB2(1,MSLB2Y1,IBL) &
      !------ PC_NOTR iterative scheme arrays  (jv, 03/2002) --
      &,PB2(1,MSLB2PCU1,IBL) , PB2(1,MSLB2PCV1,IBL) , PB2(1,MSLB2PCT1,IBL) &
      &,PB2(1,MSLB2PCPD1,IBL), PB2(1,MSLB2PCVD1,IBL), PB2(1,MSLB2PCSP1,IBL) &
      !--------------------------------------------------------
      &,PB2(1,MSLB2VDSI,IBL) &
      ! --- OUTPUT ------------------------------------------------------------
      &,ZQX,ZQY &
      &,ZDP9,ZU9,ZV9,ZT9,ZQ9 &
      &,ZO39,ZL9,ZI9,ZA9,ZC9 &
      &,PUD9(1,1,IBL),PVD9(1,1,IBL),PTD9(1,1,IBL),PQD9(1,1,IBL) &
      &,PO3P9(1,1,IBL),PLD9(1,1,IBL),PID9(1,1,IBL),PAD9(1,1,IBL) &
      ! --- INPUT-TEST --------------------------------------------------------
      &,'LAPINEB')

  ENDIF

ENDDO

!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1005,1)

!     ------------------------------------------------------------------

!*       6.    FINAL ACTIONS AND DESALLOCATIONS.
!              ---------------------------------

LSLONDEM_ACTIVE=.FALSE.

DEALLOCATE(ZDLO)
DEALLOCATE(IL0)
DEALLOCATE(ILH0)
DEALLOCATE(ZDLAT)
DEALLOCATE(ZCLA)
DEALLOCATE(ILEV)
DEALLOCATE(ZDVER)
DEALLOCATE(ZVINTW)
DEALLOCATE(ZCOSCO)
DEALLOCATE(ZSINLA)
DEALLOCATE(ZSINCO)
DEALLOCATE(ZCOPHI)

IF ( ALLOCATED( ZDLOH ) )  DEALLOCATE( ZDLOH )
IF ( ALLOCATED( IL0H ) )  DEALLOCATE( IL0H )
IF ( ALLOCATED( ZDLATH ) )  DEALLOCATE( ZDLATH )
IF ( ALLOCATED( ZCLAH ) )  DEALLOCATE( ZCLAH )
IF ( ALLOCATED( ZDVERH ) )  DEALLOCATE( ZDVERH )
IF ( ALLOCATED( ZVINTWH ) )  DEALLOCATE( ZVINTWH )


CALL GSTATS(37,1)
CALL GSTATS(8,3)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CALL_SL
