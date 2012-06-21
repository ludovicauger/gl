SUBROUTINE SCAN2MDM(CDCONF,KDIM2FP1)
!****-------------------------------------------------------------------
!**** *SCAN2MDM* - Grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   Computations in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2MDM (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------
!                  POS     - post-processing
!                  COBS    - non-lagged part of obs. computations
!                  COBSLAG - lagged part of obs. computations
!                  CAPOTX  - IO analysis CANARI
!                  QNEGHYP - confine humidity to physical quantity

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!     L. Isaksen 97-05-05 : Distributed memory version of SCAN2MSM
!     E.Andersson 97-11-17 : Introduce O3 and CIW to obs points
!     E. Holm    97-12-18  : Ozone included in assimilation/Eulerian model
!     L. Isaksen  97-05-05: Distributed memory version of SCAN2MSM
!     P.Le Moigne 97-12-02: cdconf(3:3)='2' in case of canari and Aladin
!     R.El Khatib 97-06-02: 3 NH fields
!     F.Taillefer 98-02-04: CANARI MP development (CAPOTX call)
!     K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!        relative to the halo.
!        - FPEXTPOL and SLEXTPOL merged into SLEXTPOL.
!        - FPREAD,FPWRIT and SLCOMM merged into SLCOMM.
!        - call to FPADD3P replaced by a simple memory transfer.
!     K. YESSAD 98-07-31: Removal of useless RSQM2 in 'CALL CPG'.
!        Modified 98-08-10 by K. YESSAD : removal of LRPOLE option.
!        - removal of false comments about calls to SC2GTP.
!        R.El Khatib 98-08-27: cleanup adiabatic pp.
!        98-10-08 R.El Khatib remove useless ISTGLO while calling
!                 ENDVPOS or HPOSLAG ; fullpos communications only if
!                 NFPWIDE >0
!        G. Mozdzynski 98-10-27: save grid-point trajectory
!        D. Dent       99-05-06: support for log surface pressure in FULL-POS
!        D.Salmond     99-08   : Remove NSLBCT for LMESSP=.TRUE.
!        99-04-01 R.El Khatib use ZGP(1,IEVT0 ,IBL) in fullpos
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 98-12-02 by K. YESSAD: new option LRADVTORO.
!        R.El Khatib   00-04-18 Allocation of fullpos buffer GDFPBUF moved from
!                               stepo saves memory
!        D. Dent & D.Salmond 99-09-27: 'On demand' SL communications
!        00-07-28 R.El Khatib fullpos buffer 2 only in new conf. 'G' ; 
!                             reorganize fullpos conf(5:5)
!        D. Dent       00-04-12: Support for computation of 
!                                Montgomery geopotential in full-pos
!     C. Temperton 00-02-11: computation of NVSEP (used in S/L adjoint)
!     C. Temperton 00-06-15: NVSEP -> NVSEPC,NVSEPL.
!     Y. Tremolet  00-08-09: use module TRAJECTORY
!     M. Fisher    00-10-26: wavelet Jb and Jb vertocal coordinate
!     M. Hamrud    00-10-25: Transform package
!     C. Fischer   01-03-06: Merge LAM version into global code
!     K. YESSAD    01-08-20: complete rewriting and cleaning of CPG.
!     C. Fischer   01-11-15: small bugfix for aladin Jo computation (AL15_op2)
!     C. Fischer   01-03-06: Merge LAM version into global code
!     C. Temperton 01-07-12: repair shallow-water code
!     D.Salmond    01-06-20: Introduce GP_MODEL
!     Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     R. El Khatib 01-08-07: Pruning options
!     J. Vivoda  03-2002     PC schemes for NH dynamics (LPC_XXXX keys)
!     P. Smolikova 02-09-30 : variable d4 in NH (GPPAUX etc.)
!     G. Desroziers 02-09-16 : also treat Aladin mean wind trajectory
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     G.Mozdzynski: 02-10-01 support for radiation on-demand comms
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NDGLG    ,NDGSAG   ,NDGENG   ,&
                     &NFTHER   ,NFPASS   ,NPROMA   ,NFGPUA   ,&
                     &NGT0     ,NGT1     ,NPROMV   ,NGPBLKS  ,&
                     &LGPUA    ,LSPO3    ,NUNDEFLD ,NDGSAL   ,&
                     &NDGENL
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,NSTOP    ,LIFSMIN  ,&
                     &LFPOS    ,LSPRT    ,&
                     &LOBS     ,LOBSC1   ,LOBSREF  ,&
                     &NSTART   ,LRUBC    ,LNHDYN   ,LFULLIMP ,&
                     &LELAM  ,LPC_OLD  ,LPC_FULL ,LPC_NOTR
USE YOMCT3   , ONLY : NSTEP
USE YOMDFPB  , ONLY : GDFPBUF  ,NLENDFPBL,NSTADFPB
USE YOMGEM   , ONLY : NGPTOT   ,NLOENG   ,NGPTOT_CAP
USE YOMDYN   , ONLY : NCURRENT_ITER,NSITER
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
                     &GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,&
                     &GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM    ,&
                     &OROGLL   ,OROGMM   ,OROGLM   ,GAW      ,GELAT    ,&
                     &NGPLAT
USE YOMJG    , ONLY : FGMWNE
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDOBB1 ,NSLWIDE  ,NFPWIDE
USE YOMGPUAB , ONLY : GPUABUF
USE YOMGPPB  , ONLY : GPPBUF
USE YOMDPHY  , ONLY : NGP, NCSS, NVRS
USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
USE YOMFPDIM , ONLY : NFPGT1   ,NFPAUXB  ,NFPGT0B  ,NFPPHYB  ,NFPCFUB  ,&
            &NFPXFUB ,NFPDYNB  ,NFPFBUF
USE YOMFPSC2 , ONLY : NFPROMAL ,NFPTBSRL
USE YOMVPOS  , ONLY : XFPLEV   ,NXFPLEV
USE YEMVARGP , ONLY : GVARGP
USE PTRFPB2  , ONLY : NFPVT0
USE YOMMP    , ONLY : NSLCORE   ,NFPCORE   ,&
                     &NASLB1    ,NAFPB1    ,NFPPROCS  ,&
                     &NFPMPBUFSZ,NFPRPT    ,&
                     &NFPSPT    ,NFPSENDPOS,&
                     &NFPRECVPOS,NFPSENDPTR,&
                     &NFPRECVPTR,NFPCOMM   ,&
                     &NSLSTA    ,NFPSTA    ,NSLONL    ,NFPONL    ,&
                     &NSLOFF    ,NFPOFF    ,&
                     &NFRSTLOFF ,MYFRSTACTLAT         ,MYLSTACTLAT
USE YOMOMPDIST , ONLY : GPP
USE QASSET   , ONLY : ESIG
USE QAGPSF   , ONLY : RSGPHI   ,RSGHUM
USE QALORI   , ONLY : QCAGUE
USE PTRGP0   , ONLY : MCANRI0
USE YOMMASK  , ONLY : NFIXSFLD, LSLONDEM_ACTIVE, MASK_SL2
USE YOMSP    , ONLY : SPA3,   SPSP
USE YEMSP    , ONLY : SPA1
USE TRAJECTORY, ONLY: LTRAJSAVE, LTRAJSAVE_CST, LTRAJHR, &
                    & MTRAJSFC, NGP5, NTRAJ_CST, GET_TRAJ_SFC, &
                    & STORE_TRAJ_MAIN, STORE_TRAJ_SFC, STORE_TRAJ_CST
USE YOMVAR, ONLY: LTESTVAR
USE YOMLCZ   , ONLY : LFORCEWR ,GPFORCEU ,GPFORCEV ,GPFORCET ,&
                    & GPFORCEQ ,GPFORCESP
USE PTRGPP , ONLY : MGT1,MUT1,MVT1,MSPT1,MTT1,MQT1,MO3T1,MLT1,MIT1&
                  &,MAT1,MSPDT1,MSVDT1,MSVT1,MVVELPP,MTPP,MGPUA&
                  &,MFLDSGT1,MFLDSFLT &
                  &,MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L &
                  &,MHVT0,MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0 &
                  &,MHVT0L,MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L &
                  &,MHVT0M,MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M &
                  &,MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,MEVT0,MAT0 &
                  &,MFLDSGT0
USE PTRGP5   , ONLY : MTSLNU5  ,MQLINU5  ,MFSNNU5  ,MTRENU5  ,&
                     &MWRENU5  ,MASNU5   ,MRSNU5   ,MTSNU5
USE YEMVARGP , ONLY : GVARGP
USE TESTVAR, ONLY: SAVE_TESTVAR
USE YOMAUX   , ONLY : GPPAUX,LVDAUX,NFVDAUX,NFLDSLB2AUX,MSVDAUXT1 &
		  &,MFLDSGT1AUX,MSVDAUXT0,MSVDAUXT0L,MSVDAUXT0M,MFLDSGT0AUX

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM2FP1

CHARACTER*9 CDCONF
REAL_B, ALLOCATABLE :: ZOBBUF1(:,:)
REAL_B, ALLOCATABLE :: ZGT1A(:,:)
REAL_B, ALLOCATABLE :: ZFPBUF1AUX(:,:), ZFPBUF1(:,:)
REAL_B ::  ZPARITY(NFLDOBB1)
REAL_B, ALLOCATABLE :: ZPARFP1(:)

REAL_B,DIMENSION(:,:),ALLOCATABLE :: ZUT,ZVT,ZTT,ZQT,ZZGPD,ZGPD,ZGP5,ZGP5CST
REAL_B,DIMENSION(:),ALLOCATABLE :: ZPS,ZRCORI,ZGEMU
REAL_B,DIMENSION(:),ALLOCATABLE :: ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM
REAL_B,DIMENSION(:,:),ALLOCATABLE :: ZCAGUE,ZESIG,ZSGPHI,ZSGHUM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAFPB1, IBL, ICEND, IDIVT1, IEND, IEND1, &
            &IFLDAUX, IFLDCFU, IFLDPHY, IFLDXFU, IFPDYN, &
            &IFPPHY, IGT0FPB, IMAXFLDS, IMBUF, INBPT, INDEX, INUL, &
            &IOFF, IOFFBL, IPCT, IPTX, IST, IST1, ITASK, IVORT1, &
            &JKGLO, JROF, JLEV, IBLK, ILEV, JL, JI, IDUM, &
            &IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ISVT1, IGPCOMP
!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D, LLADNMI, LLDERR, LLHFP, LLJGNR, LLWRITE, LLINC, LLVFP, &
          &LLNHSITER

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "user_clock.h"
END INTERFACE

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              --------------------------------

!*       1.1   INITIAL SETUP

CALL INI1SCAN2M(CDCONF,NCONF,LLDERR,LL2D,LLVFP,LLHFP,LLJGNR)

LLINC=.FALSE.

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

!*       1.2   CALCULATE POINTERS TO AND NUMBERS OF GT1-FIELDS

CALL INI2SCAN2M(CDCONF(8:8),LLHFP,&
               &MGT1,MUT1,MVT1,MSPT1,MTT1,MQT1,MO3T1,MLT1,MIT1,&
               &MAT1,MSPDT1,MSVDT1,MSVT1,MVVELPP,MTPP,MGPUA,&
               &MFLDSGT1,MSVDAUXT1,MFLDSGT1AUX)

!*       1.4   CONDITIONNAL ARRAYS ALLOCATION FOR TRANSMISSION COEFFICIENTS.

IPCT=1

!     ------------------------------------------------------------------
!*       2.    TRAJECTORY ETC.
!              ---------------

IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
  IMAXFLDS=MAX(NGT0+NFGPUA,MFLDSGT1+NFGPUA,NFLDSLB2,&
              &NGT1+NFGPUA,2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG)
  IF(.NOT.ALLOCATED(GPP)) THEN
    CALL ABOR1('SCAN2MDM: GPP NOT ALLOCATED')
  ENDIF
  IF(IMAXFLDS .NE. SIZE(GPP,2)) THEN
    CALL ABOR1('SCAN2MDM: GPP WRONG SECOND DIMENSION')
  ENDIF
! Auxiliary fields needed only if d4 in NH 
  IF (LVDAUX) THEN
    IMAXFLDS=3*MAX(MFLDSGT1AUX,NFLDSLB2AUX,NFVDAUX*NFLEVG)
    IF(IMAXFLDS .NE. SIZE(GPPAUX,2)) THEN
      CALL ABOR1('SCAN2MDM: GPPAUX WRONG SECOND DIMENSION')
    ENDIF
    IF(.NOT.ALLOCATED(GPPAUX)) THEN
      CALL ABOR1('SCAN2MDM: GPPAUX NOT ALLOCATED')
    ENDIF
  ENDIF
ELSEIF (CDCONF(3:3) == 'P') THEN
! Fullpos specific dimensionning
  IMAXFLDS=NFPGT0B
  IF(.NOT.ALLOCATED(GPP)) THEN
    CALL ABOR1('SCAN2MDM:GPP NOT ALLOCATED')
  ENDIF
  IF(IMAXFLDS .NE. SIZE(GPP,2)) THEN
    CALL ABOR1('SCAN2MDM:GPP WRONG SECOND DIMENSION')
  ENDIF
ELSE
  IMAXFLDS=1
  IF(.NOT.ALLOCATED(GPP)) THEN
    ALLOCATE (GPP(NPROMA,IMAXFLDS,NGPBLKS))
  ENDIF
  IF (LVDAUX) THEN
    IF(.NOT.ALLOCATED(GPPAUX)) THEN
      ALLOCATE (GPPAUX(NPROMA,IMAXFLDS,NGPBLKS))
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!              ----------------------

IF (.NOT. LFORCEWR) CALL GSTATS(8,0)

!*       3.1  COMPUTE ADRESSES

MFLDSGT0AUX=0
IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
  CALL SC2CGAP(MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L &
             &,MHVT0,MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0 &
             &,MHVT0L,MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L &
             &,MHVT0M,MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M &
             &,MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,MEVT0,MAT0,INUL &
             &,INUL,INUL,MFLDSGT0,MFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG &
             &,MSVDAUXT0,MSVDAUXT0L,MSVDAUXT0M,MFLDSGT0AUX)
ELSEIF (CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D') THEN
  CALL ABOR1('SCAN2MDM: CDCONF(3:3)= C or D not supported')
ELSEIF (CDCONF(3:3) == 'P') THEN
  MFLDSGT0=NFPGT0B
  MFLDSFLT=NFPGT0B
ENDIF

IF (LFORCEWR) THEN
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    DO JLEV=1,NFLEVG
      DO JL=1,ICEND
        ILEV=JLEV-1
        GPFORCEU(JL,JLEV,IBL,0)=GPP(JL,MUT0+ILEV,IBL)
        GPFORCEV(JL,JLEV,IBL,0)=GPP(JL,MVT0+ILEV,IBL)
        GPFORCET(JL,JLEV,IBL,0)=GPP(JL,MTT0+ILEV,IBL)
        GPFORCEQ(JL,JLEV,IBL,0)=GPP(JL,MQT0+ILEV,IBL)
        GPFORCESP(JL,IBL,0)    =GPP(JL,MSPT0,IBL)
      ENDDO
    ENDDO
  ENDDO
  RETURN
ENDIF

!*       3.2  READ UPPER AIR GRIDPOINT FILE

IF (LGPUA .AND. .NOT.LLHFP .AND. .NOT.LLJGNR .AND. .NOT.LLNHSITER) THEN
CALL GSTATS(1032,0)
!$OMP PARALLEL DO PRIVATE(JKGLO,IBL,IST,IEND)
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(GPUABUF,IPCT,JKGLO,IST,IEND,GPP(1,MFLDSGT0+1,IBL))
  ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1032,1)
ENDIF

!*       3.25 CONVERSION OF TTx ARRAY FROM 'TV' TO T

IF (LSPRT) THEN
CALL GSTATS(1033,0)
!$OMP PARALLEL DO PRIVATE(JKGLO,ICEND,IBL)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IF     (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
      CALL CTVTOT(1,ICEND,&
                 &GPP(1,MTT0,IBL),GPP(1,MQT0,IBL),&
                 &GPP(1,MLT0,IBL),GPP(1,MIT0,IBL))
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1033,1)
ENDIF

! Store surface and grid-point trajectory
! ---------------------------------------
IF (.NOT.LLNHSITER) THEN
  CALL GSTATS(15,0)

  IF (LTRAJSAVE_CST) THEN
!   This is a dirty fix.
!   The trajectory should not contain any constants.
    IF (NGP /= 0) THEN
      ALLOCATE(ZGPD(NPROMA,NGP))
      IST =1
      IBLK=0
      DO JKGLO=1,NGPTOT,NPROMA
        IBLK=IBLK+1
        IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPD)
        CALL STORE_TRAJ_CST(ZGPD,NSTEP,IBLK,IST,IEND)
      ENDDO
      DEALLOCATE(ZGPD)
    ENDIF
  ENDIF

  IF (LTRAJSAVE.AND..NOT.(LPC_FULL.AND.CDCONF.EQ.'S')) THEN
    CALL STORE_TRAJ_MAIN(SPA3,SPSP,SPA1,GPP,SIZE(GPP,2),NSTEP)
    IF (NGP /= 0) THEN
      ALLOCATE(ZGPD(NPROMA,NGP))
      IST =1
      IBLK=0
      DO JKGLO=1,NGPTOT,NPROMA
        IBLK=IBLK+1
        IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPD)
        CALL STORE_TRAJ_SFC(ZGPD,NSTEP,IBLK,IST,IEND)
      ENDDO
      DEALLOCATE(ZGPD)
    ENDIF
  ENDIF

  IF (LIFSMIN.AND.LTRAJHR.AND.LTRAJSAVE_CST) THEN
    IF (LTRAJSAVE) CALL ABOR1('SCAN2MDM: LTRAJSAVE should be false.')
    IF (NGP /= 0) THEN
      ALLOCATE(ZGPD(NPROMA,NGP))
      ALLOCATE(ZGP5(NPROMA,NGP5))
      ALLOCATE(ZGP5CST(NPROMA,NTRAJ_CST))
      IST =1
      IBLK=0
      DO JKGLO=1,NGPTOT,NPROMA
        IBLK=IBLK+1
        IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPD)

        CALL GET_TRAJ_SFC(ZGP5,ZGP5CST,NSTEP,IBLK,IST,IEND)

        IF (MTSLNU5>0) THEN
          DO JI=0,ncss-1
            ZGPD(:,MTRAJSFC(MTSLNU5+JI))=ZGP5(:,MTSLNU5+JI)
          ENDDO
        ENDIF
        IF (MQLINU5>0) THEN
          DO JI=0,ncss-1
            ZGPD(:,MTRAJSFC(MQLINU5+JI))=ZGP5(:,MQLINU5+JI)
          ENDDO
        ENDIF
        IF (MFSNNU5>0) ZGPD(:,MTRAJSFC(MFSNNU5))=ZGP5(:,MFSNNU5)
        IF (MTRENU5>0) ZGPD(:,MTRAJSFC(MTRENU5))=ZGP5(:,MTRENU5)
        IF (MWRENU5>0) ZGPD(:,MTRAJSFC(MWRENU5))=ZGP5(:,MWRENU5)
        IF (MASNU5 >0) ZGPD(:,MTRAJSFC(MASNU5 ))=ZGP5(:,MASNU5)
        IF (MRSNU5 >0) ZGPD(:,MTRAJSFC(MRSNU5 ))=ZGP5(:,MRSNU5)
        IF (MTSNU5 >0) ZGPD(:,MTRAJSFC(MTSNU5 ))=ZGP5(:,MTSNU5)
        IF (NVRS>2) THEN
          DO JI=1,NVRS-2
            ZGPD(:,MTRAJSFC(MWRENU5+JI))=ZGP5(:,MWRENU5+JI)
          ENDDO
        ENDIF

        CALL SC2WRG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPD)
      ENDDO
      DEALLOCATE(ZGPD)
      DEALLOCATE(ZGP5)
      DEALLOCATE(ZGP5CST)
    ENDIF
  ENDIF

  CALL GSTATS(15,1)
ENDIF

IF (LTESTVAR .and. NCONF==1 .and. NSTOP>1 .and. CDCONF(5:5)=='0') THEN
  CALL SAVE_TESTVAR(GPP,IMAXFLDS,MUT0,MVT0,MTT0,MQT0,MSPT0,NSTEP)
ENDIF

!*       3.3  COMPARISON WITH OBSERVATIONS.

IF (CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F') THEN

!*       3.3.1 NON-LAGGED PART OF COMPUTATIONS

  IF (.NOT.ALLOCATED(ZOBBUF1)) ALLOCATE(ZOBBUF1(NASLB1,NFLDOBB1))

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    IF (CDCONF(6:6) == 'C') THEN
      CALL COBS(1,ICEND,JKGLO &
              &,ZOBBUF1,GNORDL(IOFF),GNORDM(IOFF)&
              &,ESIG(1,IOFF),GM(IOFF)&
              &,OROG(IOFF),RCORI(IOFF)&
              &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
              &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
              &,GPP(1,MO3T0,IBL),GPP(1,MSPT0,IBL)&
              &,GPP(1,MLT0,IBL),GPP(1,MIT0,IBL)&
              &,GPP(1,MAT0,IBL))

    ELSE
      IF (LOBS) THEN
        IF (LOBSC1.OR. LOBSREF) THEN
          CALL COBS(1,ICEND,JKGLO &
                  &,ZOBBUF1,GNORDL(IOFF),GNORDM(IOFF)&
                  &,ESIG(1,IOFF),GM(IOFF)&
                  &,OROG(IOFF),RCORI(IOFF)&
                  &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
                  &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
                  &,GPP(1,MO3T0,IBL),GPP(1,MSPT0,IBL)&
                  &,GPP(1,MLT0,IBL),GPP(1,MIT0,IBL)&
                  &,GPP(1,MAT0,IBL))
        ELSE
        ENDIF
      ENDIF
    ENDIF
!    DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
!      ZOBBUF1(NSLCORE(JROF),:)=ZOBBUF1AUX(JROF-JKGLO+1,:)
!    ENDDO
  ENDDO

!*       3.3.2 DISTRIBUTED MEMORY : COMMUNICATION BETWEEN PROCESSORS

  IF (CDCONF(6:6)  ==  'C'.OR.LOBS) THEN
    
    CALL GSTATS(8,2)

    ZPARITY(1:2*NFLEVG) = -1
    ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1

    NFIXSFLD(1)=1
    NFIXSFLD(2)=0
    
    LSLONDEM_ACTIVE=.TRUE.
    IF (.NOT.LELAM) THEN
      IF(.NOT.ALLOCATED(MASK_SL2))THEN
       ALLOCATE(MASK_SL2(NASLB1+4))
      ELSE
       DEALLOCATE(MASK_SL2)
       ALLOCATE(MASK_SL2(NASLB1+4))
      ENDIF
      CALL SLEXTPOL1(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
                  &NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
                  &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
                  &NFIXSFLD,IDUM,MASK_SL2,&
                  &NFLDOBB1,ZOBBUF1,ZPARITY)
    ELSE
      CALL ESLEXTPOL1(NASLB1,NFLDOBB1,ZOBBUF1)
    ENDIF
  ENDIF
ENDIF

!*       3.3.3 LAGGED PART, WAIT EVENTS.

IF (CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F') THEN

!*       3.3.4 LAGGED PART OF COMPUTATIONS.

  IF (LOBS) THEN
    CALL COBSLAG(NASLB1,.FALSE.,ZOBBUF1)
    CALL GSTATS(8,3)
  ENDIF
ENDIF
IF (ALLOCATED(ZOBBUF1)) DEALLOCATE(ZOBBUF1)

LSLONDEM_ACTIVE=.FALSE.

!     ------------------------------------------------------------------
!*       4.    GRIDPOINT MODEL.
!             ----------------------
IF (CDCONF(4:4) /= '0') CALL GP_MODEL(CDCONF)

!     ------------------------------------------------------------------

!*       5.    POST-PROCESSING.
!              ---------------

IF (CDCONF(5:5) /= '0') THEN

  IF (CDCONF(5:5) == 'I'.OR.CDCONF(5:5) == 'A'.OR.&
   &CDCONF(5:5) == 'Z'.OR.CDCONF(5:5) == 'E') THEN
    IF (.NOT.ALLOCATED(GDFPBUF)) THEN
      ALLOCATE(NSTADFPB(NFPTBSRL))
      CALL SUFPSC2B(NFPDYNB,NSTADFPB,NLENDFPBL,NFPROMAL,NFPTBSRL)
      ALLOCATE(GDFPBUF(NLENDFPBL))
    ENDIF
  ENDIF

!*       5.1  VERTICAL POST-PROCESSING COMPUTATIONS.

  IF (LLVFP) THEN
    IF (.NOT.LFPOS) THEN
      IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,NGT1+NFGPUA))
      DO JKGLO=1,NGPTOT,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=JKGLO
        IST1=1
        IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
        CALL ECPOS(CDCONF(5:5),IST1,IEND1,IPCT,JKGLO &
                 &,GPP(1,MUT0  ,IBL),GPP(1,MUT0L ,IBL)&
                 &,GPP(1,MDIVT0,IBL),GPP(1,MVT0  ,IBL)&
                 &,GPP(1,MVT0L ,IBL),GPP(1,MVORT0,IBL)&
                 &,GPP(1,MTT0  ,IBL),GPP(1,MTT0L ,IBL)&
                 &,GPP(1,MTT0M ,IBL),GPP(1,MQT0  ,IBL)&
                 &,GPP(1,MQT0L ,IBL),GPP(1,MQT0M ,IBL)&
                 &,GPP(1,MLT0  ,IBL),GPP(1,MLT0L ,IBL)&
                 &,GPP(1,MLT0M ,IBL),GPP(1,MIT0  ,IBL)&
                 &,GPP(1,MIT0L ,IBL),GPP(1,MIT0M ,IBL)&
                 &,GPP(1,MSPT0 ,IBL),GPP(1,MSPT0L,IBL)&
                 &,GPP(1,MSPT0M,IBL),GPP(1,MSVT0 ,IBL)&
                 &,GPP(1,MAT0  ,IBL),GPP(1,MO3T0 ,IBL)&
                 &,GPP(1,MSPDT0 ,IBL),GPP(1,MSVDT0 ,IBL)&
                 &,OROG(IOFF),RCORI(IOFF),OROGL(IOFF)&
                 &,OROGM(IOFF),GM(IOFF),ZGT1A,MFLDSGT1)
        GPP(IST1:IEND1,1:MFLDSGT1,IBL)=ZGT1A(IST1:IEND1,1:MFLDSGT1)
      ENDDO
    ELSE
      IF (CDCONF(5:5) /= 'Z'.AND.CDCONF(5:5) /= 'E') THEN
        MFLDSGT1=NFPGT1
        IF(.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,MFLDSGT1))
        DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          IOFF=JKGLO
          IST1=1
          IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL VPOS(CDCONF(5:5),IST1,IEND1,IPCT,JKGLO &
                  &,MFLDSGT1,NFPAUXB &
                  &,FPVALH,FPVBH,NFPLEV &
                  &,GPP(1,MUT0  ,IBL),GPP(1,MUT0L ,IBL)&
                  &,GPP(1,MDIVT0,IBL),GPP(1,MVT0  ,IBL)&
                  &,GPP(1,MVT0L ,IBL),GPP(1,MVORT0,IBL)&
                  &,GPP(1,MTT0  ,IBL),GPP(1,MTT0L ,IBL)&
                  &,GPP(1,MTT0M ,IBL),GPP(1,MQT0  ,IBL)&
                  &,GPP(1,MQT0L ,IBL),GPP(1,MQT0M ,IBL)&
                  &,GPP(1,MLT0  ,IBL),GPP(1,MLT0L ,IBL)&
                  &,GPP(1,MLT0M ,IBL),GPP(1,MIT0  ,IBL)&
                  &,GPP(1,MIT0L ,IBL),GPP(1,MIT0M ,IBL)&
                  &,GPP(1,MSPT0 ,IBL),GPP(1,MSPT0L,IBL)&
                  &,GPP(1,MSPT0M,IBL),GPP(1,MSVT0 ,IBL)&
                  &,GPP(1,MAT0  ,IBL),GPP(1,MO3T0 ,IBL)&
                  &,GPP(1,MSPDT0 ,IBL),GPP(1,MSVDT0 ,IBL),GPP(1,MEVT0 ,IBL)&
                  &,OROG(IOFF)  ,RCORI(IOFF) ,GM(IOFF)&
                  &,OROGL(IOFF) ,OROGM(IOFF)&
                  &,XFPLEV,NXFPLEV,ZGT1A)
          IF( MFLDSGT1 > 0 ) THEN
            GPP(IST1:IEND1,1:MFLDSGT1,IBL)=ZGT1A(IST1:IEND1,1:MFLDSGT1)
          ENDIF
        ENDDO
      ELSE
        CALL ENDVPOS(CDCONF(5:5),IPCT)
      ENDIF
    ENDIF
    IF (ALLOCATED(ZGT1A)) DEALLOCATE(ZGT1A)

  ELSEIF(LLHFP) THEN

!*          5.2  HORIZONTAL POST-PROCESSING COMPUTATIONS.

    IF (NFPWIDE > 0) THEN
      IAFPB1=NAFPB1
    ELSE
      IAFPB1=NPROMA*NGPBLKS
    ENDIF

!*          5.2.1 NON-LAGGED PART OF COMPUTAIONS

    IF (CDCONF(5:5) == 'A'.OR.CDCONF(5:5) == 'I' ) THEN
      IFLDPHY=0
      IFLDCFU=0
      IFLDXFU=0
      IFLDAUX=NFPAUXB
      IGT0FPB=NFPGT0B
    ELSEIF(CDCONF(5:5) == 'P'.OR.CDCONF(5:5) == 'C'.OR.&
          &CDCONF(5:5) == 'X') THEN
      IFLDPHY=NFPPHYB
      IFLDCFU=NFPCFUB
      IFLDXFU=NFPXFUB
      IFLDAUX=0
      IGT0FPB=0
    ELSEIF(CDCONF(5:5) == 'G') THEN
      IFLDPHY=0
      IFLDCFU=0
      IFLDXFU=0
      IFLDAUX=0
      IGT0FPB=0
    ELSE
      CALL ABOR1('SCAN2MDM : INTERNAL ERROR CDCONF(5:5)')
    ENDIF
    IF (.NOT.ALLOCATED(ZFPBUF1AUX)) ALLOCATE(ZFPBUF1AUX(NPROMA,KDIM2FP1))
    IF (.NOT.ALLOCATED(ZFPBUF1)) ALLOCATE(ZFPBUF1(IAFPB1,KDIM2FP1))
    IF (.NOT.ALLOCATED(ZPARFP1)) ALLOCATE(ZPARFP1(KDIM2FP1))
    ZPARFP1(:)=_ONE_
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO

      CALL HPOS(CDCONF(5:5),ICEND,JKGLO,&
               &RCORI(IOFF),GM(IOFF),OROG(IOFF),&
               &KDIM2FP1,IGT0FPB,IFLDAUX,IFLDXFU,IFLDCFU,&
               &IFLDPHY,GPP(1,1,IBL),ZPARFP1,&
               &ZFPBUF1AUX)
      IF (KDIM2FP1 > 0) THEN
        IF (NFPWIDE > 0) THEN
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
            ZFPBUF1(NFPCORE(JROF),:)=ZFPBUF1AUX(JROF-JKGLO+1,:)
          ENDDO
        ELSE
          IOFFBL=(IBL-1)*NPROMA
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
            ZFPBUF1(IOFFBL+JROF-JKGLO+1,:)=ZFPBUF1AUX(JROF-JKGLO+1,:)
          ENDDO
        ENDIF
      ENDIF
    ENDDO
    IF (ALLOCATED(ZFPBUF1AUX)) DEALLOCATE(ZFPBUF1AUX)

!*          5.2.2 DISTRIBUTED MEMORY: COMMUNICATION BETWEEN PROCESSORS

    IF (NFPWIDE > 0) THEN

!               Buffer "FPBUF1":

      IF (KDIM2FP1 > 0) THEN
        IF (NPROC > 1) THEN
          CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,&
                     &NFPRPT,NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,&
                     &NFPRECVPTR,NFPCOMM,&
                     &IDUM,IDUM,IDUM,&
                     &KDIM2FP1,LLINC,ZFPBUF1)
        ENDIF

        CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,&
                     &NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
                     &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
                     &IDUM,IDUM,IDUM,&
                     &KDIM2FP1,ZFPBUF1,ZPARFP1)
      ENDIF

    ENDIF

!*          5.2.4 LAGGED PART OF HORIZONTAL POST-PROCESSING

    IF (CDCONF(5:5) == 'A'.OR.CDCONF(5:5) == 'I') THEN
      IFPPHY=0
      IFPDYN=NFPDYNB
    ELSEIF (CDCONF(5:5) == 'P'.OR.CDCONF(5:5) == 'C'.OR.&
           &CDCONF(5:5) == 'X') THEN
      IFPPHY=NFPFBUF
      IFPDYN=0
    ELSEIF (CDCONF(5:5) == 'G') THEN
      IFPPHY=NFPVT0
      IFPDYN=0
    ELSE
      CALL ABOR1('SCAN2MDM : INTERNAL ERROR CDCONF(5:5)')
    ENDIF

    CALL HPOSLAG(KDIM2FP1,IFPDYN,IFPPHY,IAFPB1,CDCONF(5:5),ZFPBUF1)

    IF (ALLOCATED(ZFPBUF1)) DEALLOCATE(ZFPBUF1)
    IF (ALLOCATED(ZPARFP1)) DEALLOCATE(ZPARFP1)
    
  ELSE
    CALL ABOR1('SCAN2MDM : UNKNOWN CONFIGURATION CDCONF(5:5)')
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       6.    GRID POINT CALCULATIONS FOR ANALYSIS.
!              ------------------------------------

!*       6.1  GRID PONT CALCULATIONS FOR JG

IF (LLJGNR) THEN

  IVORT1   = 1
  IUT1     = IVORT1
  IDIVT1   = IVORT1+NFLEVG
  IVT1     = IDIVT1
  ISPT1    = IDIVT1+NFLEVG
  ITT1     = ISPT1 +1
  IQT1     = ITT1  +NFLEVG
  IPTX     = IQT1
  IF( LSPO3 ) THEN
    IO3T1  = IPTX  +NFLEVG
    IPTX   = IO3T1
  ELSE
    IO3T1  = NUNDEFLD
  ENDIF
  IF( NFPASS > 0 ) THEN
    ISVT1    = IPTX  +NFLEVG
  ELSE
    ISVT1    = NUNDEFLD
  ENDIF
  MFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
  IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,MFLDSGT1))

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    IF (CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B') THEN
      CALL ABOR1('SCAN2MDM: VEC2GP CONFIGURATION NOW IN SCAN2MTL')
    ELSEIF (CDCONF(6:6) == 'S') THEN
      CALL VEC2GPFE (ICEND,JKGLO &
                   &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
                   &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
                   &,GPP(1,MO3T0,IBL),GPP(1,MSPT0,IBL))
    ELSEIF (CDCONF(6:6) == 'Y') THEN
      CALL SUSEPFCE (ICEND,JKGLO,GM(IOFF),FGMWNE(IOFF))
    ELSEIF (CDCONF(6:6) == 'Z') THEN
      CALL SUSHFCE (ICEND,JKGLO,&
                   &GPP(1,MTT0,IBL),GPP(1,MQT0,IBL),&
                   &GPP(1,MSPT0,IBL))
    ELSEIF (CDCONF(6:6) == 'G' .OR. CDCONF(6:6) == 'W') THEN
      IF (LELAM) THEN
        CALL EJGNRGG(.TRUE.,ICEND,GVARGP(IOFF) &
              &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
              &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
              &,GPP(1,MSPT0,IBL)&
              &,ZGT1A(1,IVORT1),ZGT1A(1,IDIVT1)&
              &,ZGT1A(1,ITT1),ZGT1A(1,IQT1)&
              &,ZGT1A(1,ISPT1))
      ELSE
        CALL JGNR(CDCONF(6:6),ICEND,JKGLO &
              &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
              &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
              &,GPP(1,MO3T0,IBL),GPP(1,MSVT0,IBL)&
              &,GPP(1,MSPT0,IBL)&
              &,ZGT1A(1,IVORT1),ZGT1A(1,IDIVT1)&
              &,ZGT1A(1,ITT1),ZGT1A(1,IQT1)&
              &,ZGT1A(1,IO3T1),ZGT1A(1,ISVT1)&
              &,ZGT1A(1,ISPT1))
      ENDIF
      GPP(1:ICEND,1:MFLDSGT1,IBL)=ZGT1A(1:ICEND,1:MFLDSGT1)
    ELSEIF (CDCONF(6:6) == 'X') THEN
      IF (LELAM) THEN
        CALL EJGNRGGI(.TRUE.,ICEND,GVARGP(IOFF) &
                &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
                &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
                &,GPP(1,MSPT0,IBL)&
                &,ZGT1A(1,IVORT1),ZGT1A(1,IDIVT1)&
                &,ZGT1A(1,ITT1),ZGT1A(1,IQT1)&
                &,ZGT1A(1,ISPT1))
      ELSE
        CALL JGNRI (ICEND,JKGLO &
                &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
                &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
                &,GPP(1,MO3T0,IBL),GPP(1,MSVT0,IBL)&
                &,GPP(1,MSPT0,IBL)&
                &,ZGT1A(1,IVORT1),ZGT1A(1,IDIVT1)&
                &,ZGT1A(1,ITT1),ZGT1A(1,IQT1)&
                &,ZGT1A(1,IO3T1),ZGT1A(1,ISVT1)&
                &,ZGT1A(1,ISPT1))
      ENDIF
      GPP(1:ICEND,1:MFLDSGT1,IBL)=ZGT1A(1:ICEND,1:MFLDSGT1)
    ELSEIF (CDCONF(6:6) == 'H') THEN
      CALL SUJBVCOORD (ICEND,JKGLO,&
                      &GPP(1,MTT0,IBL),GPP(1,MQT0,IBL),GPP(1,MSPT0,IBL))
    ELSEIF (CDCONF(6:6) == 'M' .OR. CDCONF(6:6) == 'N') THEN
      CALL JBVCOORD_INTERPOLATE &
              &(CDCONF(6:6),ICEND,JKGLO &
              &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
              &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
              &,GPP(1,MO3T0,IBL),GPP(1,MSVT0,IBL)&
              &,GPP(1,MSPT0,IBL)&
              &,ZGT1A(1,IUT1),ZGT1A(1,IVT1)&
              &,ZGT1A(1,ITT1),ZGT1A(1,IQT1)&
              &,ZGT1A(1,IO3T1),ZGT1A(1,ISVT1)&
              &,ZGT1A(1,ISPT1)) 
      GPP(1:ICEND,1:MFLDSGT1,IBL)=ZGT1A(1:ICEND,1:MFLDSGT1)
    ELSE
      CALL ABOR1 ('SCAN2MDM: INVALID VALUE FOR CDCONF(6:6)')
    ENDIF
  ENDDO
  DEALLOCATE(ZGT1A)
ENDIF

!*       6.2  GRID POINT CALCULATIONS FOR CANARI

IF (CDCONF(6:6) == '1') THEN
  ALLOCATE(ZUT(NPROMA,NFLEVG))
  ALLOCATE(ZVT(NPROMA,NFLEVG))
  ALLOCATE(ZTT(NPROMA,NFLEVG))
  ALLOCATE(ZQT(NPROMA,NFLEVG))
  ALLOCATE(ZPS(NPROMA))
  ALLOCATE(ZGPD(NPROMA,NGP))
  ALLOCATE(ZZGPD(NPROMA,NGP))
  ALLOCATE(ZRCORI(NPROMA))
  ALLOCATE(ZGM(NPROMA))
  ALLOCATE(ZGELAT(NPROMA))
  ALLOCATE(ZGELAM(NPROMA))
  ALLOCATE(ZGNORDL(NPROMA))
  ALLOCATE(ZGNORDM(NPROMA))
  ALLOCATE(ZGEMU(NPROMA))
  ALLOCATE(ZCAGUE(2,NPROMA))
  ALLOCATE(ZESIG(2*NFLEVG+5,NPROMA))
  ALLOCATE(ZSGPHI(NFLEVG,NPROMA))
  ALLOCATE(ZSGHUM(NFLEVG,NPROMA))
  ITASK=1
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPD)

! packing analysis points according to the required domain mask
    IMBUF=MCANRI0+2
    INDEX=0
    IOFF=JKGLO-1
    DO JROF = 1 , IEND
      IOFF=IOFF+1
      IF (ZGPD(JROF,IMBUF) > _HALF_) THEN
        INDEX=INDEX+1
        ZUT(INDEX,1:NFLEVG)=GPP(JROF,MUT0:MUT0+NFLEVG-1,IBL)
        ZVT(INDEX,1:NFLEVG)=GPP(JROF,MVT0:MVT0+NFLEVG-1,IBL)
        ZTT(INDEX,1:NFLEVG)=GPP(JROF,MTT0:MTT0+NFLEVG-1,IBL)
        ZQT(INDEX,1:NFLEVG)=GPP(JROF,MQT0:MQT0+NFLEVG-1,IBL)
        ZPS(INDEX)=GPP(JROF,MSPT0,IBL)
        ZZGPD(INDEX,:)=ZGPD(JROF,:)
        ZGM(INDEX)=GM(IOFF)
        ZGELAT(INDEX)=GELAT(IOFF)
        ZGELAM(INDEX)=GELAM(IOFF)
        ZGNORDL(INDEX)=GNORDL(IOFF)
        ZGNORDM(INDEX)=GNORDM(IOFF)
        ZGEMU(INDEX)=GEMU(IOFF)
        ZRCORI(INDEX)=RCORI(IOFF)
        ZCAGUE(:,INDEX)=QCAGUE(:,IOFF)
        ZESIG(:,INDEX)=ESIG(:,IOFF)
        ZSGPHI(:,INDEX)=RSGPHI(:,IOFF)
        ZSGHUM(:,INDEX)=RSGHUM(:,IOFF)
      ENDIF
    ENDDO
    INBPT=INDEX
    IF (INBPT > 0) THEN
! analysis
      CALL CAPOTX(ITASK,INBPT,ZUT,ZVT,ZTT,ZQT,ZPS,ZZGPD,&
                 &ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM,ZRCORI,&
                 &ZGEMU,ZCAGUE,ZESIG,ZSGPHI,ZSGHUM)
! results saving
      IOFF=JKGLO-1
      INDEX=0
      DO JROF = 1 , IEND
        IOFF=IOFF+1
        IF (ZGPD(JROF,IMBUF) > _HALF_) THEN
          INDEX=INDEX+1
          GPP(JROF,MUT0:MUT0+NFLEVG-1,IBL)=ZUT(INDEX,1:NFLEVG)
          GPP(JROF,MVT0:MVT0+NFLEVG-1,IBL)=ZVT(INDEX,1:NFLEVG)
          GPP(JROF,MTT0:MTT0+NFLEVG-1,IBL)=ZTT(INDEX,1:NFLEVG)
          GPP(JROF,MQT0:MQT0+NFLEVG-1,IBL)=ZQT(INDEX,1:NFLEVG)
          GPP(JROF,MSPT0,IBL)=ZPS(INDEX)
          ZGPD(JROF,:)=ZZGPD(INDEX,:)
          RSGPHI(:,IOFF)=ZSGPHI(:,INDEX)
          RSGHUM(:,IOFF)=ZSGHUM(:,INDEX)
        ENDIF
      ENDDO
      CALL SC2WRG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPD)
    ENDIF
  ENDDO

  IF (ALLOCATED(ZUT)) DEALLOCATE(ZUT)
  IF (ALLOCATED(ZVT)) DEALLOCATE(ZVT)
  IF (ALLOCATED(ZTT)) DEALLOCATE(ZTT)
  IF (ALLOCATED(ZQT)) DEALLOCATE(ZQT)
  IF (ALLOCATED(ZPS)) DEALLOCATE(ZPS)
  IF (ALLOCATED(ZGPD)) DEALLOCATE(ZGPD)
  IF (ALLOCATED(ZZGPD)) DEALLOCATE(ZZGPD)
  IF (ALLOCATED(ZRCORI)) DEALLOCATE(ZRCORI)
  IF (ALLOCATED(ZGM)) DEALLOCATE(ZGM)
  IF (ALLOCATED(ZGELAT)) DEALLOCATE(ZGELAT)
  IF (ALLOCATED(ZGELAM)) DEALLOCATE(ZGELAM)
  IF (ALLOCATED(ZGNORDL)) DEALLOCATE(ZGNORDL)
  IF (ALLOCATED(ZGNORDM)) DEALLOCATE(ZGNORDM)
  IF (ALLOCATED(ZCAGUE)) DEALLOCATE(ZCAGUE)
  IF (ALLOCATED(ZESIG)) DEALLOCATE(ZESIG)
  IF (ALLOCATED(ZSGPHI)) DEALLOCATE(ZSGPHI)
  IF (ALLOCATED(ZSGHUM)) DEALLOCATE(ZSGHUM)

ENDIF

CALL GSTATS(8,1)

!     ------------------------------------------------------------------
!*       7.    WRITE OUT UPPER AIR GRID-POINT DATA
!              ------------------------------------

IF (CDCONF(7:7) /= '0') THEN

!*       7.2  WRITE OUT UPPER AIR GRID-POINT DATA

  IF(LGPUA.AND..NOT.LLHFP.AND..NOT.LLVFP.AND..NOT.LLNHSITER) THEN

!    Adiabatic NNMI iteration

    LLADNMI= CDCONF(4:4) == 'E' .OR. CDCONF(4:4) == 'F'
    LLWRITE=.NOT.(LLADNMI .OR. CDCONF(4:4) == 'M')
    IF(LLWRITE) THEN
CALL GSTATS(1034,0)
!$OMP PARALLEL DO PRIVATE(JKGLO,IBL,IST,IEND)
      DO JKGLO=1,NGPTOT,NPROMA
        IBL = (JKGLO-1)/NPROMA+1
        IST  = 1
        IEND = MIN(NPROMA,NGPTOT-JKGLO+1)
        CALL SC2WRG(GPUABUF,IPCT,JKGLO,IST,IEND,GPP(1,MGPUA,IBL))
      ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1034,1)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SCAN2MDM
