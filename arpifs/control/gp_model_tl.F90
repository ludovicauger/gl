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
           &NFTHER   ,NFPASS   ,NPROMA   ,&
           &NG2D0    ,NG2D1    ,NG3D0    ,NG3D1    ,NG2D5    ,&
           &NG3D5    ,NGT0     ,NGT1     ,LSPQ     ,LSPO3    ,&
           &NGPBLKS  ,NDLON    ,NUNDEFLD
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,&
            &LSLAG    ,LOBS    ,LFULLIMP ,LNHDYN   ,&
            &LRUBC    ,LRETCFOU,LELAM ,LPC_OLD , LPC_NOTR
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1 ,&
            &NSLB1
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
USE PTRSLB1  , ONLY : RPARSL1
USE YOMMASK  , ONLY : NFIXSFLD ,LSLONDEM_ACTIVE
USE YOMLCZ   , ONLY : LFORCEWR ,GPFORCEU ,GPFORCEV ,&
           &GPFORCET,GPFORCEQ ,GPFORCESP
USE YOMOMPDIST , ONLY : LOMPDIST, GPP, GT5
USE YOEPHY  , ONLY : LEPHYS   ,LAGPHY
USE YOPHNC   , ONLY : LETRAJP
USE PTRGPP , ONLY : MGT1,MUT1,MVT1,MSPT1,MTT1,MQT1,MO3T1,MLT1,MIT1&
                  &,MAT1,MSPDT1,MSVDT1,MSVT1,MVVELPP,MTPP,MGPUA&
                  &,MFLDSGT1,MFLDSGT1A&
                  &,MVORT5,MDIVT5,MUT5,MVT5,MUT5L,MVT5L &
                  &,MHVT5,MTT5,MQT5,MO3T5,MLT5,MIT5,MSPDT5,MSVDT5 &
                  &,MHVT5L,MTT5L,MQT5L,MO3T5L,MLT5L,MIT5L,MSPDT5L,MSVDT5L &
                  &,MHVT5M,MTT5M,MQT5M,MO3T5M,MLT5M,MIT5M,MSPDT5M,MSVDT5M &
                  &,MSVT5,MSVT5L,MSVT5M,MSPT5,MSPT5L,MSPT5M,MAT5 &
                  &,MFLDSGT5,MFLDSFLT &
                  &,MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L &
                  &,MHVT0,MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0 &
                  &,MHVT0L,MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L &
                  &,MHVT0M,MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M &
                  &,MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,MEVT0,MAT0 &
                  &,MFLDSGT0

!    -------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:

CHARACTER*9,INTENT(IN) :: CDCONF

!    -------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B, ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:),ZGT1A(:,:)
REAL_B :: ZSLBUF2(NPROMA,NFLDSLB2,NGPBLKS)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBL, ICEND, ICENDE, IGPCOMP, &
             &IGL3, IGL4, IOFF, JKGLO, JROF, JFLD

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


IF (.NOT.ALLOCATED(ZSLBUF1))ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
IF (NSLPAD > 0) ZSLBUF1(:,:)=HUGE(ZZZ)

!    -------------------------------------------------------------------
!*       2.    DYNAMICS
!    -------------------------------------------------------------------

CALL GSTATS(1006,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,IGL3,IGL4,&
!$OMP&ZSLBUF1AUX,JROF,JFLD,ICENDE)

IF (.NOT.ALLOCATED(ZSLBUF1AUX))ALLOCATE (ZSLBUF1AUX(NPROMA,NFLDSLB1))

!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,IGPCOMP,NPROMA
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO

!       * IGL3: first DM-local lat index of the current NPROMA-packet.
  IGL3=NGPLAT(IOFF)-NFRSTLOFF

!       * IGL4: last DM-local lat index of the current NPROMA-packet.
  IGL4=NGPLAT(ICEND+JKGLO-1)-NFRSTLOFF

  IF(.NOT.LL2D) THEN
    CALL CPGTL(CDCONF(4:4),LRETCFOU&
     &,IGL3,IGL4,IOFF&
     &,ICEND,JKGLO,ICENDE,NGPBLKS,NGPBLKS&
     &,ZSLBUF1AUX,ZSLBUF2(1,1,IBL)&
     &,RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF)&
     &,RATATH(IOFF),RATATX(IOFF),OROG(IOFF),OROGL(IOFF)&
     &,OROGM(IOFF),OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF)&
     &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL),GPP(1,MUT0,IBL)&
     &,GPP(1,MVT0,IBL)  ,GPP(1,MTT0,IBL)  ,GPP(1,MQT0,IBL)&
     &,GPP(1,MO3T0,IBL) ,GPP(1,MSVT0,IBL),GPP(1,MSPT0,IBL)&
     &,GPP(1,MSPDT0,IBL) ,GPP(1,MSVDT0,IBL)&
     &,GPP(1,MUT0L,IBL) ,GPP(1,MVT0L,IBL),GPP(1,MTT0L,IBL)&
     &,GPP(1,MQT0L,IBL) ,GPP(1,MO3T0L,IBL)&
     &,GPP(1,MSVT0L,IBL),GPP(1,MSPT0L,IBL)&
     &,GPP(1,MSPDT0L,IBL),GPP(1,MSVDT0L,IBL)&
     &,GPP(1,MTT0M,IBL),GPP(1,MQT0M,IBL),GPP(1,MO3T0M,IBL)&
     &,GPP(1,MSVT0M,IBL),GPP(1,MSPT0M,IBL)&
     &,GPP(1,MSPDT0M,IBL),GPP(1,MSVDT0M,IBL)&
     &,GT5(1,MVORT5,IBL),GT5(1,MDIVT5,IBL),GT5(1,MUT5,IBL)&
     &,GT5(1,MVT5,IBL)  ,GT5(1,MTT5,IBL)  ,GT5(1,MQT5,IBL)&
     &,GT5(1,MO3T5,IBL) ,GT5(1,MSVT5,IBL),GT5(1,MSPT5,IBL)&
     &,GT5(1,MSPDT5,IBL) ,GT5(1,MSVDT5,IBL)&
     &,GT5(1,MUT5L,IBL) ,GT5(1,MVT5L,IBL),GT5(1,MTT5L,IBL)&
     &,GT5(1,MQT5L,IBL) ,GT5(1,MO3T5L,IBL)&
     &,GT5(1,MSVT5L,IBL),GT5(1,MSPT5L,IBL)&
     &,GT5(1,MSPDT5L,IBL),GT5(1,MSVDT5L,IBL)&
     &,GT5(1,MTT5M,IBL),GT5(1,MQT5M,IBL),GT5(1,MO3T5M,IBL)&
     &,GT5(1,MSVT5M,IBL),GT5(1,MSPT5M,IBL)&
     &,GT5(1,MSPDT5M,IBL),GT5(1,MSVDT5M,IBL))
!          move data from blocked form to latitude (NASLB1) form
    IF (LSLAG.AND..NOT.LLNHSITER) THEN
      DO JFLD=1,NFLDSLB1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
          ZSLBUF1(NSLCORE(JROF),JFLD)=ZSLBUF1AUX(JROF-JKGLO+1,JFLD)
        ENDDO
      ENDDO
    ENDIF
  ELSE
    CALL CPG2TL(CDCONF(4:4),ICEND,JKGLO &
     &,NGPBLKS,NGPBLKS,ZSLBUF1AUX,ZSLBUF2(1,1,IBL) &
     &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
     &,GOMVRL(IOFF),GOMVRM(IOFF)&
     &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
     &,GPP(1,MUT0,IBL)  ,GPP(1,MVT0,IBL)&
     &,GPP(1,MUT0L,IBL) ,GPP(1,MVT0L,IBL)&
     &,GPP(1,MDIVT0,IBL)&
     &,GPP(1,MVORT0,IBL),GPP(1,MSPT0,IBL)&
     &,GPP(1,MSPT0L,IBL)&
     &,GPP(1,MSPT0M,IBL)&
     &,GT5(1,MUT5,IBL)  ,GT5(1,MVT5,IBL)&
     &,GT5(1,MUT5L,IBL) ,GT5(1,MVT5L,IBL)&
     &,GT5(1,MDIVT5,IBL)&
     &,GT5(1,MVORT5,IBL),GT5(1,MSPT5,IBL)&
     &,GT5(1,MSPT5L,IBL)&
     &,GT5(1,MSPT5M,IBL))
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
      CALL ADD5T0G(MFLDSGT5,MFLDSGT0,1,ICEND &
       &,GT5(1,1,IBL),GPP(1,1,IBL))
    ENDIF
  ENDIF
ENDDO
!$OMP END DO
IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)

!$OMP END PARALLEL
CALL GSTATS(1006,1)

!    -------------------------------------------------------------------
!*       3.    SEMI_LAGRANGIAN INTERPOLATION
!    -------------------------------------------------------------------


IF(LSLAG.AND..NOT.LL2D)THEN

  CALL CALL_SL_TL(CDCONF(4:4),ZSLBUF1,ZSLBUF2 )

  DEALLOCATE(ZSLBUF1)

ENDIF

!    -------------------------------------------------------------------
!*       4.    ECMWF Physics (Tangent Linear)
!    -------------------------------------------------------------------

IF(LEPHYS .AND. LETRAJP)THEN

CALL GSTATS(1007,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF)
!$OMP DO SCHEDULE(DYNAMIC,1)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    IF(.NOT.LL2D) THEN
      CALL EC_PHYS_TL(CDCONF(4:4),ICEND,JKGLO,ICEND &
       &,NASLB1,NGPBLKS,ZSLBUF2(1,1,IBL),RCORI(IOFF),GEMU(IOFF)&
       &,GELAM(IOFF),GESLO(IOFF),GECLO(IOFF)&
       &,GM(IOFF),OROG(IOFF)&
       &,GNORDL(IOFF),GNORDM(IOFF),GSQM2(IOFF)&
       &,RCOLON(IOFF),RSILON(IOFF)&
       &,RINDX(IOFF),RINDY(IOFF)&
       &,GPFORCEU(1,1,IBL,0),GPFORCEV(1,1,IBL,0)&
       &,GPFORCET(1,1,IBL,0),GPFORCEQ(1,1,IBL,0) )
    ENDIF
  ENDDO
!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1007,1)

ENDIF

!    -------------------------------------------------------------------
!*       5.    TRANSFER TO T+DT ARRAYS
!    -------------------------------------------------------------------

CALL GSTATS(1008,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,ZGT1A,ICENDE)

IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,MFLDSGT1A))

!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,IGPCOMP,NPROMA
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO

  IF(LLNHSITER) ZGT1A=_ZERO_

  IF(.NOT.LL2D) THEN
    CALL CPGLAGTL(CDCONF(4:4),ICEND,JKGLO,ICENDE &
     &,NASLB1,NGPBLKS,ZSLBUF2(1,1,IBL)&
     &,GM(IOFF)&
     &,ZGT1A(1,MUT1),ZGT1A(1,MVT1)&
     &,ZGT1A(1,MTT1),ZGT1A(1,MQT1)&
     &,ZGT1A(1,MO3T1),ZGT1A(1,MSVT1)&
     &,ZGT1A(1,MSPT1),ZGT1A(1,MSPDT1),ZGT1A(1,MSVDT1)&
     &,GPFORCEU(1,1,IBL,0),GPFORCEV(1,1,IBL,0)&
     &,GPFORCET(1,1,IBL,0),GPFORCEQ(1,1,IBL,0) )
  ELSE
    CALL CPG2LGTL(CDCONF(4:4),ICEND &
     &,JKGLO,NGPBLKS,NASLB1,ZSLBUF1,ZSLBUF2(1,1,IBL),GM(IOFF)&
     &,GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
     &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)&
     &,GNORDM(IOFF),RCOLON(IOFF),RSILON(IOFF)&
     &,RINDX(IOFF),RINDY(IOFF)&
     &,ZGT1A(1,MUT1),ZGT1A(1,MVT1)&
     &,ZGT1A(1,MSPT1))
  ENDIF
  GPP(1:ICEND,1:MFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:MFLDSGT1A)
ENDDO
!$OMP END DO
!    -------------------------------------------------------------------
!*          DEALLOCATIONS
!           ----------------
IF (ALLOCATED(ZGT1A)) DEALLOCATE (ZGT1A)
!$OMP END PARALLEL
CALL GSTATS(1008,1)
IF (LSLAG.AND.LL2D) THEN
  IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
ENDIF

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE GP_MODEL_TL
