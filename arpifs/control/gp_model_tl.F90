SUBROUTINE GP_MODEL_TL(CDCONF)

!**** *GP_MODEL_TL* - Model (Tangent Linear)

!     Purpose. Interface to Tangent linear grid-point model
!     --------

!     Interface.
!     ----------
!        *CALL* *GP_MODEL_TL(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals:
!                  CPGTL   - non-lagged part of grid point computations
!                  CPG2TL  - non-lagged part of grid point computations (2D)
!                  CPGLAGTL- lagged part of grid point computations
!                  CPG2LGTL- lagged part of grid point computations (2D)
!                  EC_PHYS_TL - ECMWF Physics

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Deborah Salmond   *ECMWF*

!     Modifications.
!     --------------
!     C. Fischer   01-03-06: Merge LAM version into global code
!     J.Vivoda (03-2002) PC schemes for NH dynamics (LPC_XXXX keys) 
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,&
           &NPROMA   ,&
           &NGPBLKS  ,NDLON    ,NUNDEFLD
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,&
            &LSLAG    ,LFULLIMP ,LNHDYN   ,&
            &LRUBC    ,LELAM ,LPC_OLD , LPC_NOTR
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1 ,NFLDSLB15,NFLDSLB2
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RATATH   ,RATATX   ,&
            &NLOENG   ,NSTAGP   ,NGPTOT   ,RINDX    ,RINDY  ,&
            &NGPTOT_CAP
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
            &GELAT    ,GECLO    ,GESLO    ,GM       ,GNORDL   ,&
            &GNORDM   ,OROG     ,OROGL    ,OROGM    ,OROGLL   ,&
            &OROGMM   ,OROGLM   ,GOMVRL   ,GOMVRM   ,NGPLAT   ,&
            &NUNIQUEGP
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMVRTL  , ONLY : LOBSTL
USE YOMMP    , ONLY : NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,&
            &NSLPROCS,NSLMPBUFSZ,NSLRPT   ,NSLSPT   ,NSLSENDPOS,&
            &NSLRECVPOS,NSENDPTR,NRECVPTR ,NSLCOMM  ,NSLCORE,&
            &NPSP      ,MYSETW  ,NSLPAD   , NFRSTLOFF
USE YOMLUN   , ONLY : NULOUT
USE YOMMASK  , ONLY : NFIXSFLD ,LSLONDEM_ACTIVE
USE YOMLCZ   , ONLY : LFORCEWR ,GPFORCEU ,GPFORCEV ,&
           &GPFORCET,GPFORCEQ ,GPFORCESP
USE YOEPHY  , ONLY : LEPHYS   ,LAGPHY
USE YOPHNC   , ONLY : LETRAJP
USE YOMGMV   , ONLY : GMV,GMVS,GMV5,GMV5S,GMVT1,GMVT1S,YT0,YT1,YT9,YT5
USE YOMGFL   , ONLY : GFL,GFL5,GFLT1
USE YOM_YGFL , ONLY : YGFL

!    -------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:

CHARACTER*9,INTENT(IN) :: CDCONF

!    -------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B, ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:)
REAL_B, ALLOCATABLE :: ZSLBUF15AUX(:,:), ZSLBUF15(:,:)
REAL_B :: ZSLBUF2(NPROMA,NFLDSLB2,NGPBLKS)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBL, ICEND, ICENDE, IGPCOMP, &
             &IOFF, JKGLO, JROF, JFLD

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LL2D, LLNHSITER

! * LOCAL REAL SCALARS:
REAL_B :: ZZZ

!    -------------------------------------------------------------------
!*       1.    INITIALISATION
!    -------------------------------------------------------------------

IF(NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52) THEN
  LL2D=.TRUE.
ELSE
  LL2D=.FALSE.
ENDIF

! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LFULLIMP).AND.&
 &((LNHDYN.AND.LPC_OLD).OR.LPC_NOTR).AND.(CDCONF(4:4) == 'S')

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF
IF(.NOT.ALLOCATED(GMVT1)) ALLOCATE(GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
IF(.NOT.ALLOCATED(GMVT1S)) ALLOCATE(GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
IF(.NOT.ALLOCATED(GFLT1)) ALLOCATE(GFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS))
!

IF (.NOT.ALLOCATED(ZSLBUF1))ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
IF (NSLPAD > 0) ZSLBUF1(:,:)=HUGE(ZZZ)
IF (.NOT.ALLOCATED(ZSLBUF15))ALLOCATE (ZSLBUF15(NASLB1,NFLDSLB15))
IF (NSLPAD > 0) ZSLBUF15(:,:)=HUGE(ZZZ)

!    -------------------------------------------------------------------
!*       2.    DYNAMICS
!    -------------------------------------------------------------------

CALL GSTATS(1006,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,&
!$OMP&ZSLBUF1AUX,ZSLBUF15AUX,JROF,JFLD,ICENDE)

IF (.NOT.ALLOCATED(ZSLBUF1AUX))ALLOCATE (ZSLBUF1AUX(NPROMA,NFLDSLB1))
IF (.NOT.ALLOCATED(ZSLBUF15AUX))ALLOCATE (ZSLBUF15AUX(NPROMA,NFLDSLB15))

!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,IGPCOMP,NPROMA
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO

  IF(.NOT.LL2D) THEN
    CALL CPGTL(CDCONF(4:4),&
     & IOFF,&
     & ICEND,JKGLO,ICENDE,&
     & ZSLBUF1AUX,ZSLBUF15AUX,ZSLBUF2(1,1,IBL),&
     & RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF),&
     & RATATH(IOFF),RATATX(IOFF),OROG(IOFF),OROGL(IOFF),&
     & OROGM(IOFF),OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF),&
     & GMV(1,1,1,IBL),GMVS(1,1,IBL),GFL(1,1,1,IBL),&
     & GMV5(1,1,1,IBL),GMV5S(1,1,IBL),GFL5(1,1,1,IBL),&
     & GMVT1(1,1,1,IBL),GMVT1S(1,1,IBL),GFLT1(1,1,1,IBL),&
     &'CPGTL')

!          move data from blocked form to latitude (NASLB1) form
    IF (LSLAG.AND..NOT.LLNHSITER) THEN
      DO JFLD=1,NFLDSLB1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
          ZSLBUF1(NSLCORE(JROF),JFLD)=ZSLBUF1AUX(JROF-JKGLO+1,JFLD)
        ENDDO
      ENDDO
      DO JFLD=1,NFLDSLB15
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
          ZSLBUF15(NSLCORE(JROF),JFLD)=ZSLBUF15AUX(JROF-JKGLO+1,JFLD)
        ENDDO
      ENDDO
    ENDIF
  ELSE
    CALL CPG2TL(CDCONF(4:4),ICEND,JKGLO, NGPBLKS,NGPBLKS &
     &,ZSLBUF1AUX,ZSLBUF2(1,1,IBL),GMV(1,1,1,IBL),GMVS(1,1,IBL) &
     &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
     &,GOMVRL(IOFF),GOMVRM(IOFF)&
     &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
     &,GMV(1,1,YT0%MU,IBL)  ,GMV(1,1,YT0%MV,IBL)&
     &,GMV(1,1,YT0%MUL,IBL) ,GMV(1,1,YT0%MVL,IBL)&
     &,GMV(1,1,YT0%MDIV,IBL)&
     &,GMV(1,1,YT0%MVOR,IBL),GMVS(1,YT0%MSP,IBL)&
     &,GMVS(1,YT0%MSPL,IBL)&
     &,GMVS(1,YT0%MSPM,IBL)&
     &,GMV(1,1,YT9%MU,IBL) ,GMV(1,1,YT9%MV,IBL)&
     &,GMV(1,1,YT9%MDIV,IBL)&
     &,GMVS(1,YT9%MSP,IBL)&
     &,GMVS(1,YT9%MSPL,IBL),GMVS(1,YT9%MSPM,IBL)&
     &,GMVT1(1,1,YT1%MU,IBL)  ,GMVT1(1,1,YT1%MV,IBL)&
     &,GMVT1S(1,YT1%MSP,IBL)&
     &,GMV5(1,1,YT5%MU,IBL)  ,GMV5(1,1,YT5%MV,IBL)&
     &,GMV5(1,1,YT5%MUL,IBL) ,GMV5(1,1,YT5%MVL,IBL)&
     &,GMV5(1,1,YT5%MDIV,IBL)&
     &,GMV5(1,1,YT5%MVOR,IBL),GMV5S(1,YT5%MSP,IBL)&
     &,GMV5S(1,YT5%MSPL,IBL)&
     &,GMV5S(1,YT5%MSPM,IBL))
    !          move data from blocked form to latitude (NASLB1) form
    IF (LSLAG) THEN
      DO JFLD=1,NFLDSLB1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
          ZSLBUF1(NSLCORE(JROF),JFLD)=ZSLBUF1AUX(JROF-JKGLO+1,JFLD)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF(CDCONF(6:6) == 'V') THEN
    IF(.NOT. LOBSTL) THEN
      GMV(:,:,1:YT0%NDIM,IBL)=GMV(:,:,1:YT0%NDIM,IBL)+GMV5(:,:,1:YT5%NDIM,IBL)
      GMVS(:,1:YT0%NDIMS,IBL)=GMVS(:,1:YT0%NDIMS,IBL)+GMV5S(:,1:YT5%NDIMS,IBL)
      GFL(:,:,1:YGFL%NDIM0,IBL)=GFL(:,:,1:YGFL%NDIM0,IBL)+&
       & GFL5(:,:,1:YGFL%NDIM5,IBL)
    ENDIF
  ENDIF
ENDDO
!$OMP END DO
IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
IF (ALLOCATED(ZSLBUF15AUX)) DEALLOCATE(ZSLBUF15AUX)

!$OMP END PARALLEL
CALL GSTATS(1006,1)

!    -------------------------------------------------------------------
!*       3.    SEMI_LAGRANGIAN INTERPOLATION
!    -------------------------------------------------------------------


IF(LSLAG.AND..NOT.LL2D)THEN

  CALL CALL_SL_TL(CDCONF(4:4),ZSLBUF1,ZSLBUF15,ZSLBUF2,GFLT1 )

  DEALLOCATE(ZSLBUF1)
  DEALLOCATE(ZSLBUF15)

ENDIF

!    -------------------------------------------------------------------
!*       4.    ECMWF Physics (Tangent Linear)
!    -------------------------------------------------------------------

IF(LEPHYS .AND. LETRAJP)THEN

CALL GSTATS(1007,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    IF(.NOT.LL2D) THEN
      CALL EC_PHYS_TL(CDCONF(4:4),ICEND,JKGLO,ICEND &
       &,NASLB1,NGPBLKS,ZSLBUF2(1,1,IBL)&
       &,GMV(1,1,1,IBL),GMVS(1,1,IBL),GFL(1,1,1,IBL)&
       &,GMVT1(1,1,1,IBL),GMVT1S(1,1,IBL),GFLT1(1,1,1,IBL)&
       &,RCORI(IOFF),GEMU(IOFF)&
       &,GELAM(IOFF),GESLO(IOFF),GECLO(IOFF)&
       &,GM(IOFF),OROG(IOFF)&
       &,GNORDL(IOFF),GNORDM(IOFF),GSQM2(IOFF)&
       &,RCOLON(IOFF),RSILON(IOFF)&
       &,RINDX(IOFF),RINDY(IOFF)&
       &,GPFORCEU(1,1,IBL,0),GPFORCEV(1,1,IBL,0)&
       &,GPFORCET(1,1,IBL,0),GPFORCEQ(1,1,IBL,0) )
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1007,1)

ENDIF

!    -------------------------------------------------------------------
!*       5.    TRANSFER TO T+DT ARRAYS
!    -------------------------------------------------------------------

CALL GSTATS(1008,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,ICENDE)
!$OMP DO SCHEDULE(STATIC)
DO JKGLO=1,IGPCOMP,NPROMA
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO


  IF(.NOT.LL2D) THEN
    CALL CPGLAGTL(CDCONF(4:4),ICEND,JKGLO,ICENDE, &
     &ZSLBUF2(1,1,IBL),&
     &GM(IOFF),&
     &GMV(1,1,1,IBL),GMVS(1,1,IBL),GFL(1,1,1,IBL),&
     &GMVT1(1,1,1,IBL),GMVT1S(1,1,IBL),GFLT1(1,1,1,IBL))

  ELSE
    CALL CPG2LGTL(CDCONF(4:4),ICEND,JKGLO,NGPBLKS,NASLB1&
     &,ZSLBUF1,ZSLBUF2(1,1,IBL),GMV(1,1,1,IBL),GMVS(1,1,IBL)&
     &,GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
     &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)&
     &,GNORDM(IOFF),RCOLON(IOFF),RSILON(IOFF)&
     &,RINDX(IOFF),RINDY(IOFF)&
     &,GMVT1(1,1,YT1%MU,IBL)  ,GMVT1(1,1,YT1%MV,IBL)&
     &,GMVT1S(1,YT1%MSP,IBL))
  ENDIF
ENDDO
!$OMP END DO
!    -------------------------------------------------------------------
!*          DEALLOCATIONS
!           ----------------
!$OMP END PARALLEL
CALL GSTATS(1008,1)
IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE GP_MODEL_TL
