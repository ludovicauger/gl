SUBROUTINE SCAN2MTL(CDCONF)

!**** *SCAN2MTL* - Interface to computations in grid-point space

!     Purpose. Interface to computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MTL(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------
!                  LCNORGGTL - multiply gridpoint fields by scalar mask
!                  QNEGHYP   - confine humidity to physical quantity
!                  QNEGHYPTL - confine humidity to physical quantity, TL
!                  COBS    - prepare horizontal interpolation at obs points
!                  COBSTL  - prepare horizontal interpolation at obs points, TL
!                  COBSLAG - perform horizontal interpolation at obs points
!                  GP_MODEL_TL - Tangent Linear Model

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original 91-04-01 Mats Hamrud
!        Modified 93-04-13 L.Labbe (Interface for SC2CGAP)
!        Modified 93-11-19 M.Hamrud (Use only one Fourier file)
!        Modified 93-11-19 M.Hamrud (Use only one Fourier file)
!        Modified 94-04-06 R. El Khatib (ISTRIDE instead of LLDERR)
!                            as argument to SC2RDF
!        Modified 94-05-18 J.N.Thepaut : Humidity control in var. job
!        Modified 94-09-12 R. El Khatib : Remove call to POS
!        Modified 94-06-18 J.N.Thepaut : Introduction of obs handling in the TL
!        Modified 94-06-20 by M.Hamrud : upper air grid-point file
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        Modified 95-10-30 by M.Hamrud (Changed CDCONF def.)
!        Modified 95-12-05 F. Bouttier : call obs operators for trajectory
!        Modified 96-02-20 L. Isaksen  : Message passing option added
!        Modified 97-04-04 M. Janiskova : spectral transforms for rad.coef.
!        Modified 97-06-05 G. Mozdzynski : New semi-lagrangian communication
!        Modified 97-11-17 E.Andersson : Introduce O3 and CIW to obs points
!        Modified 97-12-18 E. Holm: Ozone included in Eulerian model
!                                   for data assimilation
!        Modified 98-02-04 E.Andersson : Sigma_b and BgQC for radiances
!        Modified 97-12-02 F. Taillefer :  add ESIG in COBS calls
!        Modified 98-01-21 K. YESSAD: merge of some FULL-POS and SL routines
!           relative to the halo.
!        Modified 98-06-16 C. Temperton: TL of semi-Lagrangian
!        Modified 98-10-27 G. Mozdzynski : load grid-point trajectory
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified 99-02-01 M. Charron non-hydrostatic
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-03-10 C. Temperton: Add code for the case
!                                        (LMESSP.AND.LSLAG)
!        Modified 99-08    D.Salmond   : Remove NSLBCT for LMESSP=.TRUE.
!        Modified 99-08-23 C. Temperton: TL of semi-Lagrangian (3D model)
!        Modified 00-08-11 Y. Tremolet : use module TRAJECTORY
!        Modified 00-10-25 M.Hamrud    : Transform package
!        C. Fischer   01-03-06: Merge LAM version into global code
!        Modified 01-06-20 D.Salmond   : Introduce GP_MODEL_TL
!        Modified 02-10-01 G.Mozdzynski: support for radiation on-demand comms
!        Modified 02-09-30 P. Smolikova : Interface to SC2CGAP for d4 in NH
!        C. Fischer 03-06-03 : use igpcomp/ngptot_cap in call to cobs for LAM/Jo
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,&
           &NG2D0    ,NG3D0    ,NG2D5    ,NG3D5    ,LSPQ     ,LSPO3    ,&
           &NGPBLKS  ,NDGLG    ,NDLON    ,NUNDEFLD ,NDGSAG   ,NDGENG   ,&
           &NDGENL   ,NDGSAL
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,LSLAG    ,LOBS     ,LRUBC    ,&
           &LELAM    ,LNHDYN
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RATATH   ,RATATX   ,&
            &NGPTOT   ,RINDX    ,RINDY   ,NGPTOT_CAP,NLOENG
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
            &GELAT    ,GECLO    ,GESLO    ,GM       ,GNORDL   ,&
            &GNORDM   ,OROG     ,OROGL    ,OROGM    ,OROGLL   ,&
            &OROGMM   ,OROGLM   ,GOMVRL   ,GOMVRM   ,NGPLAT   ,&
            &NUNIQUEGP
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMGT0B  , ONLY : GPDEPART
USE YOMVRTL  , ONLY : LOBSTL
USE YOMMP    , ONLY : NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,NSLCORE,&
            & NSLPAD ,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
USE YOMVAR   , ONLY : NSIM4D, NSIM4DL, LTESTVAR
USE QASSET   , ONLY : ESIG
USE YOMLUN   , ONLY : NULOUT
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMRCOEF , ONLY : LRCOEF
USE YOMMASK  , ONLY : NFIXSFLD ,LSLONDEM_ACTIVE, MASK_SL2
USE TRAJECTORY, ONLY: LTRAJGP, GET_TRAJ_GRID
USE YOMLCZ   , ONLY : LFORCEWR ,GPFORCEU ,GPFORCEV ,&
           &GPFORCET,GPFORCEQ ,GPFORCESP
USE YOMOMPDIST , ONLY : LOMPDIST, GPP, GT5
USE YOEPHLI , ONLY : LPHYLIN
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
USE YOMSP    , ONLY : SPA3,   SPSP
USE TESTVAR, ONLY: SAVE_TESTVAR

IMPLICIT NONE

!     DUMMY INTEGER SCALARS

CHARACTER*9 CDCONF
REAL_B, ALLOCATABLE :: ZGT1A(:,:)
REAL_B, ALLOCATABLE :: ZPERTTSG(:), ZPERTTS(:)
REAL_B, ALLOCATABLE :: ZOBBUF1(:,:)
REAL_B, ALLOCATABLE :: ZOBBUF5(:,:)
REAL_B :: ZPARITY(NFLDOBB1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBL, ICEND, ICSTA, IGPTRAJFLDS, INUL, IOFF, IPTX, &
           & JKGLO, JROF, JLEV, ILEV, JL, JFLD, IGPCOMP,IMAXFLDS, &
           & IDUM, ICENDE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDERR

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------
! RESET of LPHYLIN moved out of CPGLAGTL
!
LPHYLIN=.TRUE.

!*       1.1.1 INITIAL SETUP

IF(CDCONF(3:3) == 'B'.OR. CDCONF(3:3) == 'D') THEN
  LLDERR=.FALSE.
ELSE
  LLDERR=.TRUE.
ENDIF

IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

!    -------------------------------------------------------------------
!*       2.   TRAJECTORY HANDLING
!             -------------------

IF(CDCONF(5:5) /= 'L') THEN
  IF( LTRAJGP )THEN
    IF( NG3D0 /= NG3D5.OR. NG2D0 /= NG2D5 )THEN
      WRITE(NULOUT,'("SCAN2MTL:FIELD NUMBER PROBLEM")')
      WRITE(NULOUT,'("SCAN2MTL:NG3D0,NG3D5=",2(2X,I6))')NG3D0,NG3D5
      WRITE(NULOUT,'("SCAN2MTL:NG2D0,NG2D5=",2(2X,I6))')NG2D0,NG2D5
      CALL ABOR1('SCAN2MTL:FIELD NUMBER PROBLEM')
    ENDIF

!             retrieve grid-point trajectory

    IF (.NOT.ALLOCATED(GT5)) ALLOCATE (GT5(NPROMA,IGPTRAJFLDS,NGPBLKS))
    CALL GSTATS(15,0)
    CALL GET_TRAJ_GRID(GT5,IGPTRAJFLDS,NSTEP)
    CALL GSTATS(15,1)
  ELSE
    IF(.NOT.ALLOCATED(GT5)) CALL ABOR1('SCAN2MTL:GT5 NOT ALLOCATED')
  ENDIF
ENDIF

IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == 'P') THEN
  IF (LIDMODEL .AND. CDCONF(6:6)=='V') THEN
    GPDEPART(:,1:IGPTRAJFLDS,:) = GPP(:,1:IGPTRAJFLDS,:)
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!    -------------------------------------------------------------------

CALL GSTATS(34,0)

!*       3.1   COMPARISON WITH OBSERVATIONS.

!                  NOT DONE IN SCAN2MTL


!*       3.15  COMPUTE ADDRESSES FOR T5 AND T0 GRID POINT ARRAYS

CALL SC2CGAP(MVORT5,MDIVT5,MUT5,MVT5,MUT5L,MVT5L &
 &,MHVT5,MTT5,MQT5,MO3T5,MLT5,MIT5,MSPDT5,MSVDT5 &
 &,MHVT5L,MTT5L,MQT5L,MO3T5L,MLT5L,MIT5L,MSPDT5L,MSVDT5L &
 &,MHVT5M,MTT5M,MQT5M,MO3T5M,MLT5M,MIT5M,MSPDT5M,MSVDT5M &
 &,MSVT5,MSVT5L,MSVT5M,MSPT5,MSPT5L,MSPT5M,INUL,MAT5,INUL &
 &,INUL,INUL,MFLDSGT5,MFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG &
 &,INUL,INUL,INUL,INUL)


CALL SC2CGAP(MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L &
 &,MHVT0,MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0 &
 &,MHVT0L,MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L &
 &,MHVT0M,MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M &
 &,MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,INUL,MAT0,INUL &
 &,INUL,INUL,MFLDSGT0,MFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG &
 &,INUL,INUL,INUL,INUL)

MGT1    = 1
MUT1    = MGT1
MVT1    = MUT1 +NFLEVG
MSPT1   = MVT1 +NFLEVG
MTT1    = MSPT1+1
IPTX    = MTT1
IF( LSPQ ) THEN
  MQT1  = IPTX +NFLEVG
  IPTX  = MQT1
ELSE
  MQT1  = NUNDEFLD
ENDIF
IF( LSPO3 ) THEN
  MO3T1 = IPTX +NFLEVG
  IPTX  = MO3T1
ELSE
  MO3T1 = NUNDEFLD
ENDIF
IF (LNHDYN) THEN
  MSPDT1= IPTX + NFLEVG
  IPTX = MSPDT1
  MSVDT1= IPTX + NFLEVG
  IPTX = MSVDT1
ELSE
  MSPDT1= NUNDEFLD
  MSVDT1= NUNDEFLD
ENDIF
IF( NFPASS > 0 ) THEN
  MSVT1   = IPTX +NFLEVG
ELSE
  MSVT1   = NUNDEFLD
ENDIF
MFLDSGT1A = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

IF (LTESTVAR .AND. NSIM4D==NSIM4DL) THEN
  IMAXFLDS=SIZE(GPP,2)
  CALL SAVE_TESTVAR(GPP,IMAXFLDS,MUT0,MVT0,MTT0,MQT0,MSPT0,NSTEP)
ENDIF

!    -------------------------------------------------------------------
!*       4.    GRID POINT CALCULATIONS FOR ANALYSIS
!              -------------------------------------


!*       4.1   COMPARISON WITH OBSERVATIONS.

IF (CDCONF(6:6) == 'V') THEN

!*       4.1.1 PRE-INTERPOLATION PART OF COMPUTATIONS



  IF (LIDMODEL) THEN
    GPP(:,1:IGPTRAJFLDS,:) = GPDEPART(:,1:IGPTRAJFLDS,:)
  ENDIF

  IF (LOBS) THEN
    IF (.NOT. ALLOCATED(ZOBBUF1))   ALLOCATE (ZOBBUF1(NASLB1,NFLDOBB1))
    IF (.NOT. ALLOCATED(ZOBBUF5))   ALLOCATE (ZOBBUF5(NASLB1,NFLDOBB1))

CALL GSTATS(1041,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,ICENDE,IBL,IOFF)
!$OMP DO SCHEDULE(DYNAMIC,1)
    DO JKGLO=1,IGPCOMP,NPROMA
      ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
      ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO
      IF(CDCONF(4:4) == '0')   THEN
        IF(.NOT.LOBSTL) THEN
          CALL ADD5T0G(MFLDSGT5,MFLDSGT0,&
           &1,ICEND,&
           &GT5(1,1,IBL),GPP(1,1,IBL))
        ENDIF
      ENDIF
      IF(LOBSTL)THEN
!                 Grab & fill trajectory buffers first
!                 Only needs to be done once when GOM5 arrys kept
        IF (NSIM4D == 0) THEN
          CALL COBS(1,ICEND,JKGLO,ICENDE&
           &,ZOBBUF5,GNORDL(IOFF),GNORDM(IOFF)&
           &,ESIG(1,IOFF)&
           &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
           &,GT5(1,MUT5,IBL),GT5(1,MVT5,IBL)&
           &,GT5(1,MTT5,IBL),GT5(1,MQT5,IBL)&
           &,GT5(1,MO3T5,IBL),GT5(1,MSPT5,IBL)&
           &,GT5(1,MLT5,IBL),GT5(1,MIT5,IBL)&
           &,GT5(1,MAT5,IBL))
        ENDIF

!                 fill perturbation buffers later
        CALL COBSTL(1,ICEND,JKGLO,ICENDE &
         &,ZOBBUF1,GNORDL(IOFF),GNORDM(IOFF)&
         &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
         &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
         &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
         &,GPP(1,MO3T0,IBL),GPP(1,MSPT0,IBL)&
         &,GPP(1,MLT0,IBL),GPP(1,MIT0,IBL)&
         &,GPP(1,MAT0,IBL))

      ELSE
!                 Do COBS on X5+X0 arrays = X+dX
        CALL COBS(1,ICEND,JKGLO,ICENDE&
         &,ZOBBUF1,GNORDL(IOFF),GNORDM(IOFF)&
         &,ESIG(1,IOFF)&
         &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
         &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
         &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
         &,GPP(1,MO3T0,IBL),GPP(1,MSPT0,IBL)&
         &,GPP(1,MLT0,IBL),GPP(1,MIT0,IBL)&
         &,GPP(1,MAT0,IBL))
      ENDIF
    ENDDO
!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1041,1)

  
 
!*    4.1.2      DISTRIBUTED MEMORY : SEMI-LAGRANGIAN COMMUNICATION

    ZPARITY(1:2*NFLEVG) = -1
    ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1

    LSLONDEM_ACTIVE=.TRUE.

    NFIXSFLD(1)=1
    NFIXSFLD(2)=0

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


    IF (LOBSTL.AND.NSIM4D == 0) THEN

      CALL SLEXTPOL1(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
       &NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
       &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
       &NFIXSFLD,IDUM,MASK_SL2,&
       &NFLDOBB1,ZOBBUF5,ZPARITY)
      
    ENDIF


!*       4.3.2 INTRPOLATIONS

    IF(LOBSTL)THEN
!               Interpolate trajectory into GOMU5 arrays first, keep buffers
      IF (NSIM4D == 0) THEN
        CALL COBSLAG(NASLB1,.TRUE.,ZOBBUF5)
      ENDIF

!               Interpolate perturbation into GOMU arrays, release buffers
      CALL COBSLAG(NASLB1,.FALSE.,ZOBBUF1)

    ELSE
!               Interpolate X5+X0 into GOMU arrays, release buffers
      CALL COBSLAG(NASLB1,.FALSE.,ZOBBUF1)
    ENDIF

    IF (ALLOCATED(ZOBBUF1)) DEALLOCATE(ZOBBUF1)
    IF (ALLOCATED(ZOBBUF5)) DEALLOCATE(ZOBBUF5)

    LSLONDEM_ACTIVE = .FALSE.
  ENDIF

!*       4.2   GRID PONT CALCULATIONS FOR SIGMA_B OR SIGMA_A

ELSEIF (CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B') THEN


  ALLOCATE(ZPERTTSG(NDGLG*NDLON))
  ALLOCATE(ZPERTTS(NGPTOT))
  CALL GASDEV(ZPERTTSG,NDGLG*NDLON)
  ZPERTTS(1:NGPTOT)=ZPERTTSG(NUNIQUEGP(1:NGPTOT))
  DEALLOCATE(ZPERTTSG)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL VEC2GP (CDCONF(6:6),ICEND,JKGLO &
     &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
     &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
     &,GPP(1,MVORT0,IBL),GPP(1,MO3T0,IBL),GPP(1,MSPT0,IBL)&
     &,GT5(1,MUT5,IBL),GT5(1,MVT5,IBL)&
     &,GT5(1,MTT5,IBL),GT5(1,MQT5,IBL)&
     &,GT5(1,MVORT5,IBL),GT5(1,MO3T5,IBL)&
     &,GT5(1,MSPT5,IBL),OROG(IOFF),ZPERTTS(IOFF))
  ENDDO
  DEALLOCATE(ZPERTTS)
ENDIF

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL (TANGENT LINEAR).
!     ------------------------------------------------------------------
IF (CDCONF(4:4) /= '0') CALL GP_MODEL_TL(CDCONF)



!    -------------------------------------------------------------------
!*    6. NORM LOCALIZATION
!    -------------------------------------------------------------------

IF(CDCONF(5:5) == 'L')THEN


  ICSTA=1

  IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,MFLDSGT1A))
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    IF(LFORCEWR) THEN
      DO JLEV=1,NFLEVG
        DO JL=ICSTA,ICEND
          ILEV=JLEV-1
          GPFORCEU(JL,JLEV,IBL,0)=GPP(JL,MUT0+ILEV,IBL)
          GPFORCEV(JL,JLEV,IBL,0)=GPP(JL,MVT0+ILEV,IBL)
          GPFORCET(JL,JLEV,IBL,0)=GPP(JL,MTT0+ILEV,IBL)
          GPFORCEQ(JL,JLEV,IBL,0)=GPP(JL,MQT0+ILEV,IBL)
          GPFORCESP(JL,IBL,0)    =GPP(JL,MSPT0,IBL)
        ENDDO
      ENDDO
    ENDIF

    CALL LCNORGGTL (ICSTA,ICEND &
     &,GELAM(IOFF),GELAT(IOFF),GM(IOFF)&
     &,GPP(1,MUT0,IBL) ,GPP(1,MVT0,IBL) ,GPP(1,MTT0,IBL)&
     &,GPP(1,MQT0,IBL) ,GPP(1,MSPT0,IBL)&
     &,ZGT1A(1,MUT1) ,ZGT1A(1,MVT1) ,ZGT1A(1,MTT1)&
     &,ZGT1A(1,MQT1) ,ZGT1A(1,MSPT1))

    GPP(1:ICEND,1:MFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:MFLDSGT1A)
  ENDDO
    IF (ALLOCATED(ZGT1A)) DEALLOCATE (ZGT1A)
ENDIF
CALL GSTATS(34,1)

!    -------------------------------------------------------------------
!*       7.    DEALLOCATIONS
!    -------------------------------------------------------------------

IF (CDCONF(6:6) /= 'A' .AND. CDCONF(6:6) /= 'B') THEN
  IF (ALLOCATED(GT5) .AND. .NOT. LOMPDIST .AND. (NCURRENT_ITER == NSITER))&
   & DEALLOCATE(GT5)
ENDIF

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE SCAN2MTL
