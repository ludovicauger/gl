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
!     ----------   SC2CGAPTC - compute pointers for gridpoint array
!                              corresponding to radiation coefficients
!                  CPGTL   - non-lagged part of grid point computations
!                  CPG2TL  - non-lagged part of grid point computations (2D)
!                  CPGLAGTL- lagged part of grid point computations
!                  CPG2LGTL- lagged part of grid point computations (2D)
!                  LCNORGGTL - multiply gridpoint fields by scalar mask
!                  QNEGHYP   - confine humidity to physical quantity
!                  QNEGHYPTL - confine humidity to physical quantity, TL
!                  COBS    - prepare horizontal interpolation at obs points
!                  COBSTL  - prepare horizontal interpolation at obs points, TL
!                  COBSLAG - perform horizontal interpolation at obs points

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
!     C. Fischer   01-03-06: Merge LAM version into global code
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NFLEVL   ,NFLEVG   ,&
           &NFTHER   ,NFPASS   ,NPROMA   ,NFGPUA   ,NGTC     ,&
           &NG2D0    ,NG2D1    ,NG3D0    ,NG3D1    ,NG2D5    ,&
           &NG3D5    ,NGT0     ,NGT1     ,LSPQ     ,LSPO3    ,&
           &NGPBLKS  ,NDGLG    ,NDLON    ,NUNDEFLD
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,&
            &LSLAG    ,LOBS     ,LRETC   ,LWRTC    ,&
            &LRUBC    ,LRETCFOU ,LELAM   ,LNHDYN   ,LFULLIMP
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1 ,&
            &NSLB1
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RATATH   ,RATATX   ,&
            &NLOENG   ,NSTAGP   ,NGPTOT   ,RINDX    ,RINDY   ,&
            &NGPTOT_CAP
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
            &GELAT    ,GECLO    ,GESLO    ,GM       ,GNORDL   ,&
            &GNORDM   ,OROG     ,OROGL    ,OROGM    ,OROGLL   ,&
            &OROGMM   ,OROGLM   ,GOMVRL   ,GOMVRM   ,NGPLAT   ,&
            &NUNIQUEGP
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMGT5B  , ONLY : NGPSTROW ,NGPENDROW
USE YOMGT0B  , ONLY : GPDEPART
USE YOMRINC  , ONLY : LNEGHYP
USE YOMVRTL  , ONLY : LOBSTL
USE YOMMP    , ONLY : NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,&
            &NSLPROCS,NSLMPBUFSZ,NSLRPT   ,NSLSPT   ,NSLSENDPOS,&
            &NSLRECVPOS,NSENDPTR,NRECVPTR ,NSLCOMM  ,NSLCORE,&
            &NPSP      ,MYSETW  ,NSLPAD   , NFRSTLOFF
USE YOMVAR   , ONLY : NSIM4D
USE QASSET   , ONLY : ESIG
USE YOMLUN   , ONLY : NULOUT
USE PTRSLB1  , ONLY : RPARSL1
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMFFTTC , ONLY : RBASCOTC ,RBASSITC
USE YOMFOUTC , ONLY : RFORAB3C ,RFORAB4C ,RFORAB6C ,RFORAB3N ,&
           &RFORAB4N ,RFORAB6N ,RFORAT1C ,RFORAT2C ,RFORAT3C ,&
           &RFORAT4C ,RFORAT5C ,RFORAT1N ,RFORAT2N ,RFORAT3N ,&
           &RFORAT4N ,RFORAT5N ,RFOCOR   ,RFOAC
USE YOMRCOEF , ONLY : LRCOEF
USE YOMSPTC  , ONLY : SPAC
USE YOMMASK  , ONLY : NFIXSFLD ,LSLONDEM_ACTIVE
USE TRAJECTORY, ONLY: LTRAJGP, GET_TRAJ_GRID
USE YOMLCZ   , ONLY : LFORCEWR ,GPFORCEU ,GPFORCEV ,&
           &GPFORCET,GPFORCEQ ,GPFORCESP
USE YOMOMPDIST , ONLY : LOMPDIST, GPP, GT5
USE YOEPHLI , ONLY : LPHYLIN

IMPLICIT NONE

!     DUMMY INTEGER SCALARS

CHARACTER*9 CDCONF
REAL_B, ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:),ZGT1A(:,:)
REAL_B, ALLOCATABLE :: ZPERTTSG(:), ZPERTTS(:)
REAL_B :: ZSLBUF2(NPROMA,NFLDSLB2,NGPBLKS)
REAL_B, ALLOCATABLE :: ZOBBUF1AUX(:,:), ZOBBUF1(:,:)
REAL_B, ALLOCATABLE :: ZOBBUF5AUX(:,:), ZOBBUF5(:,:)
REAL_B,ALLOCATABLE :: ZGTC(:,:,:)
REAL_B :: ZPARITY(NFLDOBB1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAC, IAT0, IAT5, IBL, IBLTC, ICEND, ICENDE, IGPCOMP,&
             &ICOR, ICSTA, IDIVT0, IDIVT5,  &
             &IFLDSFLT, IFLDSFLTTC, IFLDSGT0, IFLDSGT5, &
             &IFLDSGTC, IFLDSGT1A, IGL3, IGL4, IGPTRAJFLDS, &
             &IGT1, IHVT0, IHVT0L, IHVT0M, IHVT5, IHVT5L, &
             &IHVT5M, IIFLDSFLTTC, IIFLDSGT1, IIFLDSGTC, &
             &IIT0, IIT0L, IIT0M, IIT5, IIT5L, IIT5M, &
             &ILT0, ILT0L, ILT0M, ILT5, ILT5L, ILT5M, &
             &INUL, IO3T0, IO3T0L, IO3T0M, &
             &IO3T1, IO3T5, IO3T5L, IO3T5M, IOFF,  &
             &IPTX, IQT0, IQT0L, IQT0M, IQT1, IQT5, IQT5L, &
             &IQT5M, IRAB3C, IRAB3N, IRAB4C, IRAB4N, IRAB6C, &
             &IRAB6N, IRAT1C, IRAT1N, IRAT2C, IRAT2N, IRAT3C, &
             &IRAT3N, IRAT4C, IRAT4N, IRAT5C, IRAT5N, ISPD0, &
             &ISPD0L, ISPD0M, ISPD1, ISPD5, ISPD5L, ISPD5M, &
             &ISPT0, ISPT0L, ISPT0M, ISPT1, ISPT5, ISPT5L, &
             &ISPT5M,  ISVD0, ISVD0L, ISVD0M, &
             &ISVD1, ISVD5, ISVD5L, ISVD5M, ISVT0, ISVT0L, &
             &ISVT0M, ISVT1, ISVT5, ISVT5L, ISVT5M, ITT0, &
             &ITT0L, ITT0M, ITT1, ITT5, ITT5L, ITT5M, IUT0, &
             &IUT0L, IUT1, IUT5, IUT5L, IVORT0, IVORT5, &
             &IVT0, IVT0L, IVT1, IVT5, IVT5L, JKGLO, JROF, &
             &JLEV, ILEV, JL, JFLD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D, LLDERR, LLINC, LLNHSFIRST, LLNHSITER

!     LOCAL REAL SCALARS
REAL_B :: ZZZ

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------
! RESET of LPHYLIN moved out of CPGLAGTL
!
LPHYLIN=.TRUE.

!*       1.1.1 INITIAL SETUP
ISPD1=1
ISVD1=1

IF(CDCONF(3:3) == 'B'.OR. CDCONF(3:3) == 'D') THEN
  LLDERR=.FALSE.
ELSE
  LLDERR=.TRUE.
ENDIF
IF(NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
   &NCONF/10 == 32.OR.NCONF/10 == 42.OR.&
   &NCONF/10 == 52.OR.NCONF/10 == 62) THEN
  LL2D=.TRUE.
ELSE
  LL2D=.FALSE.
ENDIF

! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LNHDYN.AND.(.NOT.LFULLIMP).AND.NSITER > 0.AND.NCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LFULLIMP).AND.&
 &(LNHDYN).AND.(CDCONF(4:4) == 'S')

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

!*       1.1.2   CONDITIONNAL ARRAYS ALLOCATION FOR TRANSMISSION COEFFICIENTS.

IF (LRETCFOU.OR.LRCOEF) THEN
  ALLOCATE(ZGTC(NPROMA,NGTC,1))
ELSE
  ALLOCATE(ZGTC(NPROMA,NGTC,NGPBLKS))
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

    IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5
    IF (.NOT.ALLOCATED(GT5)) ALLOCATE (GT5(NPROMA,IGPTRAJFLDS,NGPBLKS))
    CALL GET_TRAJ_GRID(GT5,IGPTRAJFLDS,NSTEP)
  ELSE
    IF(.NOT.ALLOCATED(GT5)) CALL ABOR1('SCAN2MTL:GT5 NOT ALLOCATED')
  ENDIF
ENDIF

IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == 'P') THEN
  IF (LIDMODEL .AND. CDCONF(6:6)=='V') THEN
    IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5
    GPDEPART(:,1:IGPTRAJFLDS,:) = GPP(:,1:IGPTRAJFLDS,:)
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!              ----------------------

CALL GSTATS(34,0)

!*       3.1   COMPARISON WITH OBSERVATIONS.

!                  NOT DONE IN SCAN2MTL


!*       3.15  COMPUTE ADDRESSES FOR T5 AND T0 GRID POINT ARRAYS

CALL SC2CGAP(IVORT5,IDIVT5,IUT5,IVT5,IUT5L,IVT5L &
 &,IHVT5,ITT5,IQT5,IO3T5,ILT5,IIT5,ISPD5,ISVD5 &
 &,IHVT5L,ITT5L,IQT5L,IO3T5L,ILT5L,IIT5L,ISPD5L,ISVD5L &
 &,IHVT5M,ITT5M,IQT5M,IO3T5M,ILT5M,IIT5M,ISPD5M,ISVD5M &
 &,ISVT5,ISVT5L,ISVT5M,ISPT5,ISPT5L,ISPT5M,INUL,IAT5,INUL &
 &,INUL,INUL,IFLDSGT5,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)


CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
 &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
 &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
 &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
 &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,INUL,IAT0,INUL &
 &,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

CALL SC2CGAPTC(LRCOEF,.FALSE.,LRETC,.FALSE.,LRETCFOU,.FALSE. &
 &,IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N &
 &,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C &
 &,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N &
 &,ICOR,IAC &
 &,IFLDSGTC)
IFLDSFLTTC=IFLDSGTC

!    -------------------------------------------------------------------
!*       5.    GRID POINT CALCULATIONS FOR ANALYSIS
!              -------------------------------------


!*       5.1   COMPARISON WITH OBSERVATIONS.

IF (CDCONF(6:6) == 'V') THEN

!*       5.1.1 PRE-INTERPOLATION PART OF COMPUTATIONS



  IF (LIDMODEL) THEN
    IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5
    GPP(:,1:IGPTRAJFLDS,:) = GPDEPART(:,1:IGPTRAJFLDS,:)
  ENDIF

  IF (LOBS) THEN
    IF (.NOT. ALLOCATED(ZOBBUF1))   ALLOCATE (ZOBBUF1(NASLB1,NFLDOBB1))
    IF (.NOT. ALLOCATED(ZOBBUF1AUX))ALLOCATE (ZOBBUF1AUX(NPROMA,NFLDOBB1))
    IF (.NOT. ALLOCATED(ZOBBUF5))   ALLOCATE (ZOBBUF5(NASLB1,NFLDOBB1))
    IF (.NOT. ALLOCATED(ZOBBUF5AUX))ALLOCATE (ZOBBUF5AUX(NPROMA,NFLDOBB1))

    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO
      IF(CDCONF(4:4) == '0')   THEN
        IF(LOBSTL) THEN
          IF(LNEGHYP)THEN
            CALL QNEGHYPTL(1,ICEND &
             &,GPP(1,IQT0,IBL),GPP(1,ITT0,IBL)&
             &,GPP(1,ISPT0,IBL)&
             &,GT5(1,IQT5,IBL),GT5(1,ITT5,IBL)&
             &,GT5(1,ISPT5,IBL))
          ENDIF
        ELSE
          CALL ADD5T0G(IFLDSGT5,IFLDSGT0,&
           &1,ICEND,&
           &GT5(1,1,IBL),GPP(1,1,IBL))
          IF(LNEGHYP) THEN
            !              extra security for q
            CALL QNEGHYP(1,ICEND &
             &,GPP(1,IQT0,IBL),GPP(1,ITT0,IBL)&
             &,GPP(1,ISPT0,IBL))
          ENDIF
        ENDIF
      ENDIF
      IF(LOBSTL)THEN
!                 Grab & fill trajectory buffers first
!                 Only needs to be done once when GOM5 arrys kept
        IF (NSIM4D == 0) THEN
          CALL COBS(1,ICEND,JKGLO&
           &,ZOBBUF5AUX,GNORDL(IOFF),GNORDM(IOFF)&
           &,ESIG(1,IOFF)&
           &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
           &,GT5(1,IUT5,IBL),GT5(1,IVT5,IBL)&
           &,GT5(1,ITT5,IBL),GT5(1,IQT5,IBL)&
           &,GT5(1,IO3T5,IBL),GT5(1,ISPT5,IBL)&
           &,GT5(1,ILT5,IBL),GT5(1,IIT5,IBL)&
           &,GT5(1,IAT5,IBL))
          DO JFLD=1,NFLDOBB1
            DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
              ZOBBUF5(NSLCORE(JROF),JFLD)=ZOBBUF5AUX(JROF-JKGLO+1,JFLD)
            ENDDO
          ENDDO
        ENDIF

!                 fill perturbation buffers later
        CALL COBSTL(1,ICEND,JKGLO &
         &,ZOBBUF1AUX,GNORDL(IOFF),GNORDM(IOFF)&
         &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
         &,GPP(1,IUT0,IBL),GPP(1,IVT0,IBL)&
         &,GPP(1,ITT0,IBL),GPP(1,IQT0,IBL)&
         &,GPP(1,IO3T0,IBL),GPP(1,ISPT0,IBL)&
         &,GPP(1,ILT0,IBL),GPP(1,IIT0,IBL)&
         &,GPP(1,IAT0,IBL))

        DO JFLD=1,NFLDOBB1
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
            ZOBBUF1(NSLCORE(JROF),JFLD)=ZOBBUF1AUX(JROF-JKGLO+1,JFLD)
          ENDDO
        ENDDO
      ELSE
!                 Do COBS on X5+X0 arrays = X+dX
        CALL COBS(1,ICEND,JKGLO&
         &,ZOBBUF1AUX,GNORDL(IOFF),GNORDM(IOFF)&
         &,ESIG(1,IOFF)&
         &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
         &,GPP(1,IUT0,IBL),GPP(1,IVT0,IBL)&
         &,GPP(1,ITT0,IBL),GPP(1,IQT0,IBL)&
         &,GPP(1,IO3T0,IBL),GPP(1,ISPT0,IBL)&
         &,GPP(1,ILT0,IBL),GPP(1,IIT0,IBL)&
         &,GPP(1,IAT0,IBL))
        DO JFLD=1,NFLDOBB1
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
            ZOBBUF1(NSLCORE(JROF),JFLD)=ZOBBUF1AUX(JROF-JKGLO+1,JFLD)
          ENDDO
        ENDDO
      ENDIF
    ENDDO

    IF (ALLOCATED(ZOBBUF1AUX)) DEALLOCATE (ZOBBUF1AUX)
    IF (ALLOCATED(ZOBBUF5AUX)) DEALLOCATE (ZOBBUF5AUX)
  
 
!*    5.1.2      DISTRIBUTED MEMORY : SEMI-LAGRANGIAN COMMUNICATION

    ZPARITY(1:2*NFLEVG) = -1
    ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1

    LSLONDEM_ACTIVE=.TRUE.

    NFIXSFLD(1)=1
    NFIXSFLD(2)=0

    CALL SLEXTPOL1(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
     &NFLDOBB1,ZOBBUF1,ZPARITY)


    IF (LOBSTL.AND.NSIM4D == 0) THEN

      CALL SLEXTPOL1(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
       &NFLDOBB1,ZOBBUF5,ZPARITY)
      
    ENDIF


!*       5.3.2 INTRPOLATIONS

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

!*       5.2   GRID PONT CALCULATIONS FOR SIGMA_B OR SIGMA_A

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
     &,GPP(1,IUT0,IBL),GPP(1,IVT0,IBL)&
     &,GPP(1,ITT0,IBL),GPP(1,IQT0,IBL)&
     &,GPP(1,IVORT0,IBL),GPP(1,IO3T0,IBL),GPP(1,ISPT0,IBL)&
     &,GT5(1,IUT5,IBL),GT5(1,IVT5,IBL)&
     &,GT5(1,ITT5,IBL),GT5(1,IQT5,IBL)&
     &,GT5(1,IVORT5,IBL),GT5(1,IO3T5,IBL)&
     &,GT5(1,ISPT5,IBL),OROG(IOFF),ZPERTTS(IOFF))
  ENDDO
  DEALLOCATE(ZPERTTS)
ENDIF

!*       3.2   NON-LAGGED PART OF GRID-POINT COMPUTATIONS

IF(CDCONF(4:4) /= '0')THEN

  IF (.NOT.ALLOCATED(ZSLBUF1))ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
  IF (NSLPAD > 0) ZSLBUF1(:,:)=HUGE(ZZZ)

!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IBLTC,IOFF,IGL3,IGL4,&
!$OMP&ZSLBUF1AUX,JROF,JFLD)

  IF (.NOT.ALLOCATED(ZSLBUF1AUX))ALLOCATE (ZSLBUF1AUX(NPROMA,NFLDSLB1))

!$OMP DO SCHEDULE(DYNAMIC,1)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IF(LRETCFOU.OR.LRCOEF) THEN
      IBLTC=1
    ELSE
      IBLTC=IBL
    ENDIF
    IOFF=JKGLO

!       * IGL3: first DM-local lat index of the current NPROMA-packet.
    IGL3=NGPLAT(IOFF)-NFRSTLOFF

!       * IGL4: last DM-local lat index of the current NPROMA-packet.
    IGL4=NGPLAT(ICEND+JKGLO-1)-NFRSTLOFF

    IF(.NOT.LL2D) THEN
      CALL CPGTL(CDCONF(4:4),LRETCFOU,LRETC&
       &,IGL3,IGL4,IOFF&
       &,ICEND,JKGLO,ICENDE,NGPBLKS,NGPBLKS&
       &,ZSLBUF1AUX,ZSLBUF2(1,1,IBL)&
       &,RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF)&
       &,RATATH(IOFF),RATATX(IOFF),OROG(IOFF),OROGL(IOFF)&
       &,OROGM(IOFF),OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF)&
       &,RBASCOTC(1,IOFF),RBASSITC(1,IOFF)&
       &,GPP(1,IVORT0,IBL),GPP(1,IDIVT0,IBL),GPP(1,IUT0,IBL)&
       &,GPP(1,IVT0,IBL)  ,GPP(1,ITT0,IBL)  ,GPP(1,IQT0,IBL)&
       &,GPP(1,IO3T0,IBL) ,GPP(1,ISVT0,IBL),GPP(1,ISPT0,IBL)&
       &,GPP(1,ISPD0,IBL) ,GPP(1,ISVD0,IBL)&
       &,GPP(1,IUT0L,IBL) ,GPP(1,IVT0L,IBL),GPP(1,ITT0L,IBL)&
       &,GPP(1,IQT0L,IBL) ,GPP(1,IO3T0L,IBL)&
       &,GPP(1,ISVT0L,IBL),GPP(1,ISPT0L,IBL)&
       &,GPP(1,ISPD0L,IBL),GPP(1,ISVD0L,IBL)&
       &,GPP(1,ITT0M,IBL),GPP(1,IQT0M,IBL),GPP(1,IO3T0M,IBL)&
       &,GPP(1,ISVT0M,IBL),GPP(1,ISPT0M,IBL)&
       &,GPP(1,ISPD0M,IBL),GPP(1,ISVD0M,IBL)&
       &,GT5(1,IVORT5,IBL),GT5(1,IDIVT5,IBL),GT5(1,IUT5,IBL)&
       &,GT5(1,IVT5,IBL)  ,GT5(1,ITT5,IBL)  ,GT5(1,IQT5,IBL)&
       &,GT5(1,IO3T5,IBL) ,GT5(1,ISVT5,IBL),GT5(1,ISPT5,IBL)&
       &,GT5(1,ISPD5,IBL) ,GT5(1,ISVD5,IBL)&
       &,GT5(1,IUT5L,IBL) ,GT5(1,IVT5L,IBL),GT5(1,ITT5L,IBL)&
       &,GT5(1,IQT5L,IBL) ,GT5(1,IO3T5L,IBL)&
       &,GT5(1,ISVT5L,IBL),GT5(1,ISPT5L,IBL)&
       &,GT5(1,ISPD5L,IBL),GT5(1,ISVD5L,IBL)&
       &,GT5(1,ITT5M,IBL),GT5(1,IQT5M,IBL),GT5(1,IO3T5M,IBL)&
       &,GT5(1,ISVT5M,IBL),GT5(1,ISPT5M,IBL)&
       &,GT5(1,ISPD5M,IBL),GT5(1,ISVD5M,IBL)&
       &,SPAC(1,1)&
       &,RFORAB3C(1,0,IGL3),RFORAB4C(1,0,IGL3)&
       &,RFORAB6C(1,0,IGL3),RFORAB3N(1,0,IGL3)&
       &,RFORAB4N(1,0,IGL3),RFORAB6N(1,0,IGL3)&
       &,RFORAT1C(1,0,IGL3),RFORAT2C(1,0,IGL3)&
       &,RFORAT3C(1,0,IGL3),RFORAT4C(1,0,IGL3)&
       &,RFORAT5C(1,0,IGL3),RFORAT1N(1,0,IGL3)&
       &,RFORAT2N(1,0,IGL3),RFORAT3N(1,0,IGL3)&
       &,RFORAT4N(1,0,IGL3),RFORAT5N(1,0,IGL3)&
       &,RFOCOR(1,0,IGL3),RFOAC(1,0,IGL3)&
       &,ZGTC(1,IRAB3C,IBLTC),ZGTC(1,IRAB4C,IBLTC)&
       &,ZGTC(1,IRAB6C,IBLTC),ZGTC(1,IRAB3N,IBLTC)&
       &,ZGTC(1,IRAB4N,IBLTC),ZGTC(1,IRAB6N,IBLTC)&
       &,ZGTC(1,IRAT1C,IBLTC),ZGTC(1,IRAT2C,IBLTC)&
       &,ZGTC(1,IRAT3C,IBLTC),ZGTC(1,IRAT4C,IBLTC)&
       &,ZGTC(1,IRAT5C,IBLTC),ZGTC(1,IRAT1N,IBLTC)&
       &,ZGTC(1,IRAT2N,IBLTC),ZGTC(1,IRAT3N,IBLTC)&
       &,ZGTC(1,IRAT4N,IBLTC),ZGTC(1,IRAT5N,IBLTC)&
       &,ZGTC(1,ICOR,IBLTC),ZGTC(1,IAC,IBLTC))
!          move data from blocked form to latitude (NASLB1) form
      IF (LSLAG.AND..NOT.(CDCONF(4:4) == 'S'.AND.LNHDYN)) THEN
        DO JFLD=1,NFLDSLB1
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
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
       &,GPP(1,IUT0,IBL)  ,GPP(1,IVT0,IBL)&
       &,GPP(1,IUT0L,IBL) ,GPP(1,IVT0L,IBL)&
       &,GPP(1,IDIVT0,IBL)&
       &,GPP(1,IVORT0,IBL),GPP(1,ISPT0,IBL)&
       &,GPP(1,ISPT0L,IBL)&
       &,GPP(1,ISPT0M,IBL)&
       &,GT5(1,IUT5,IBL)  ,GT5(1,IVT5,IBL)&
       &,GT5(1,IUT5L,IBL) ,GT5(1,IVT5L,IBL)&
       &,GT5(1,IDIVT5,IBL)&
       &,GT5(1,IVORT5,IBL),GT5(1,ISPT5,IBL)&
       &,GT5(1,ISPT5L,IBL)&
       &,GT5(1,ISPT5M,IBL))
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
      IF(LOBSTL) THEN
        IF(LNEGHYP)THEN
          CALL QNEGHYPTL(1,ICEND &
           &,GPP(1,IQT0,IBL),GPP(1,ITT0,IBL)&
           &,GPP(1,ISPT0,IBL)&
           &,GT5(1,IQT5,IBL),GT5(1,ITT5,IBL)&
           &,GT5(1,ISPT5,IBL))
        ENDIF
      ELSE
        CALL ADD5T0G(IFLDSGT5,IFLDSGT0,1,ICEND &
         &,GT5(1,1,IBL),GPP(1,1,IBL))
        IF(LNEGHYP) THEN
!              extra security for q
          CALL QNEGHYP(1,ICEND &
           &,GPP(1,IQT0,IBL),GPP(1,ITT0,IBL)&
           &,GPP(1,ISPT0,IBL))
        ENDIF
      ENDIF
    ENDIF
  ENDDO
!$OMP END DO
  IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)

!$OMP END PARALLEL
ENDIF

!*       3.4   LAGGED PART, WAIT EVENTS.

IF(CDCONF(4:4) /= '0')THEN


  IGT1    = 1
  IUT1    = IGT1
  IVT1    = IUT1 +NFLEVG
  ISPT1   = IVT1 +NFLEVG
  ITT1    = ISPT1+1
  IPTX    = ITT1
  IF( LSPQ ) THEN
    IQT1  = IPTX +NFLEVG
    IPTX  = IQT1
  ELSE
    IQT1  = NUNDEFLD
  ENDIF
  IF( LSPO3 ) THEN
    IO3T1 = IPTX +NFLEVG
    IPTX  = IO3T1
  ELSE
    IO3T1 = NUNDEFLD
  ENDIF
  IF (LNHDYN) THEN
    ISPD1= IPTX + NFLEVG
    IPTX = ISPD1
    ISVD1= IPTX + NFLEVG
    IPTX = ISVD1
  ELSE
    ISPD1= NUNDEFLD
    ISVD1= NUNDEFLD
  ENDIF
  IF( NFPASS > 0 ) THEN
    ISVT1   = IPTX +NFLEVG
  ELSE
    ISVT1   = NUNDEFLD
  ENDIF
  IFLDSGT1A = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
!*       3.5   LAGGED PART OF GRIDPOINT COMPUTATIONS.

  IF(LSLAG.AND..NOT.LL2D)THEN

    CALL CALL_SL_TL(CDCONF(4:4),ZSLBUF1,ZSLBUF2 )

    DEALLOCATE(ZSLBUF1)

  ENDIF

!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,ZGT1A,ICENDE)

  IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,IFLDSGT1A))

!$OMP DO SCHEDULE(DYNAMIC,1)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    IF(LLNHSITER) ZGT1A=_ZERO_

    IF(.NOT.LL2D) THEN
      CALL CPGLAGTL(CDCONF(4:4),ICEND,JKGLO,ICENDE &
       &,NASLB1,NGPBLKS,ZSLBUF2(1,1,IBL),RCORI(IOFF),GEMU(IOFF)&
       &,GELAM(IOFF),GESLO(IOFF),GECLO(IOFF)&
       &,GM(IOFF),OROG(IOFF)&
       &,GNORDL(IOFF),GNORDM(IOFF),GSQM2(IOFF)&
       &,RCOLON(IOFF),RSILON(IOFF)&
       &,RINDX(IOFF),RINDY(IOFF)&
       &,ZGT1A(1,IUT1),ZGT1A(1,IVT1)&
       &,ZGT1A(1,ITT1),ZGT1A(1,IQT1)&
       &,ZGT1A(1,IO3T1),ZGT1A(1,ISVT1)&
       &,ZGT1A(1,ISPT1),ZGT1A(1,ISPD1),ZGT1A(1,ISVD1)&
       &,GPFORCEU(1,1,IBL,0),GPFORCEV(1,1,IBL,0)&
       &,GPFORCET(1,1,IBL,0),GPFORCEQ(1,1,IBL,0) )
    ELSE
      CALL CPG2LGTL(CDCONF(4:4),ICEND &
       &,JKGLO,NGPBLKS,NASLB1,ZSLBUF1,ZSLBUF2(1,1,IBL),GM(IOFF)&
       &,GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
       &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)&
       &,GNORDM(IOFF),RCOLON(IOFF),RSILON(IOFF)&
       &,RINDX(IOFF),RINDY(IOFF)&
       &,ZGT1A(1,IUT1),ZGT1A(1,IVT1)&
       &,ZGT1A(1,ISPT1))
    ENDIF
    GPP(1:ICEND,1:IFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1A)
  ENDDO
!$OMP END DO
  IF (ALLOCATED(ZGT1A)) DEALLOCATE (ZGT1A)
!$OMP END PARALLEL

  IF (LSLAG.AND.LL2D) THEN
    IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
  ENDIF
ENDIF


!    -------------------------------------------------------------------
!*    4. NORM LOCALIZATION
!        -----------------

IF(CDCONF(5:5) == 'L')THEN

  IGT1    = 1
  IUT1    = IGT1
  IVT1    = IUT1 +NFLEVG
  ISPT1   = IVT1 +NFLEVG
  ITT1    = ISPT1+1
  IPTX    = ITT1
  IF( LSPQ ) THEN
    IQT1  = IPTX +NFLEVG
    IPTX  = IQT1
  ELSE
    IQT1  = NUNDEFLD
  ENDIF
  IF( LSPO3 ) THEN
    IO3T1 = IPTX +NFLEVG
    IPTX  = IO3T1
  ELSE
    IO3T1 = NUNDEFLD
  ENDIF
  IF( NFPASS > 0 ) THEN
    ISVT1   = IPTX +NFLEVG
  ELSE
    ISVT1   = NUNDEFLD
  ENDIF
  IFLDSGT1A = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

  ICSTA=1

  IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,IFLDSGT1A))
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    IF(LFORCEWR) THEN
      DO JLEV=1,NFLEVG
        DO JL=ICSTA,ICEND
          ILEV=JLEV-1
          GPFORCEU(JL,JLEV,IBL,0)=GPP(JL,IUT0+ILEV,IBL)
          GPFORCEV(JL,JLEV,IBL,0)=GPP(JL,IVT0+ILEV,IBL)
          GPFORCET(JL,JLEV,IBL,0)=GPP(JL,ITT0+ILEV,IBL)
          GPFORCEQ(JL,JLEV,IBL,0)=GPP(JL,IQT0+ILEV,IBL)
          GPFORCESP(JL,IBL,0)    =GPP(JL,ISPT0,IBL)
        ENDDO
      ENDDO
    ENDIF

    CALL LCNORGGTL (ICSTA,ICEND &
     &,GELAM(IOFF),GELAT(IOFF),GM(IOFF)&
     &,GPP(1,IUT0,IBL) ,GPP(1,IVT0,IBL) ,GPP(1,ITT0,IBL)&
     &,GPP(1,IQT0,IBL) ,GPP(1,ISPT0,IBL)&
     &,ZGT1A(1,IUT1) ,ZGT1A(1,IVT1) ,ZGT1A(1,ITT1)&
     &,ZGT1A(1,IQT1) ,ZGT1A(1,ISPT1))

    GPP(1:ICEND,1:IFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1A)
  ENDDO
    IF (ALLOCATED(ZGT1A)) DEALLOCATE (ZGT1A)
ENDIF
CALL GSTATS(34,1)

!    -------------------------------------------------------------------
!*       8.    DEALLOCATIONS
!              -------------

IF (ALLOCATED(ZGTC)) DEALLOCATE(ZGTC)
IF (ALLOCATED(GT5) .AND. .NOT. LOMPDIST .AND. (NCURRENT_ITER == NSITER))&
 & DEALLOCATE(GT5)

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE SCAN2MTL
