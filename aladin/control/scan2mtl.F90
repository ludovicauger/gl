SUBROUTINE SCAN2MTL(CDCONF,KWORK,PSLBUF1,PSLBUF2,KBLOCKS,&
                    &KSLB1,KSLB2,KOBB1,POBBUF1,POBBUF5)

!**** *SCAN2MTL* - Multi tasking interface to computations in grid-point space

!     Purpose. Multi tasking interface to computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MTL(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KWORK  - size of work array for F.T.
!                              POBBUF1,POBBUF5 - buffers for obs operators

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------   SC2CGAPTC - compute pointers for gridpoint array
!                              corresponding to radiation coefficients
!                  SC2RDF  - read in fourier data
!                  FTINVH  - inverse Fourier tranform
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
!                  FTDIRH  - direct Fourier transform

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
!        Modified 98-04-22 C. Fischer : duplicate for Aladin (e601)
!        Modified 98-06-16 C. Temperton: TL of semi-Lagrangian
!        Modified 98-10-27 G. Mozdzynski : load grid-point trajectory
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified 99-02-01 M. Charron : non-hydrostatic
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-03-10 C. Temperton: Add code for the case
!                                        (LMESSP.AND.LSLAG)
!        Modified 99-08    D.Salmond   : Remove NSLBCT for LMESSP=.TRUE.
!        Modified 00-02-04 C. Fischer  : NGPTOTA loops in distributed memory
!        Modified 99-08-23 C. Temperton: TL of semi-Lagrangian (3D model)
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSA    ,NDGUN    ,&
            &NDGUNL   ,NDGUX    ,NDGUXL   ,NDLON    ,NFGPNH   ,&
            &NFGPUA   ,NFLEVL   ,NFLEVG   ,NFPASS   ,NFTHER   ,&
            &NGPBLKS  ,NGTC     ,NGT0     ,NGT1     ,NG2D0    ,&
            &NG2D1    ,NG2D5    ,NG3D0    ,NG3D1    ,NG3D5    ,&
            &NPROMA   ,LSPO3    ,LSPQ     ,NUNDEFLD
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,NMESSP   ,LMLTSK   ,&
            &LSLAG    ,LOBS     ,LMESSP   ,LRETC    ,&
            &LWRTC    ,LNHDYN   ,LRUBC    ,LRETCFOU
USE YOMCT1   , ONLY : LTRAJGP
USE YOMCT3   , ONLY : NSTEP
USE YOMMUL   , ONLY : MLAT
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NSC2EV   ,NSC2EVO  ,&
            &NSLWIDE  ,NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1 ,NSLBR    ,&
            &NSLB1    ,NCIST    ,NCIEND
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RATATH   ,RATATX   ,&
            &NLOENG   ,NSTAGP   ,NGPTOT   ,RINDX    ,RINDY   ,&
            &NGPTOTA
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
            &GELAT    ,GECLO    ,GESLO    ,GM       ,GNORDL   ,&
            &GNORDM   ,OROG     ,OROGL    ,OROGM    ,OROGLL   ,&
            &OROGMM   ,OROGLM   ,GOMVRL   ,GOMVRM   ,NGPLAT   ,&
            &NUNIQUEGP
USE YOMGT5B  , ONLY : GPTRAJ   ,GPTRAJPK ,NGPSTROW ,NGPENDROW
USE YOMGT0B  , ONLY : GPDEPART
USE YOMRINC  , ONLY : LNEGHYP
USE YOMVRTL  , ONLY : LOBSTL
USE YOMMP    , ONLY : NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,&
            &NSLPROCS,NSLMPBUFSZ,NSLRPT   ,NSLSPT   ,NSLSENDPOS,&
            &NSLRECVPOS,NSENDPTR,NRECVPTR ,NSLCOMM  ,NSLCORE,&
            &NPSP      ,MYSETW  ,NULTPP   ,NSLPAD   ,NFRSTLOFF
USE YOMVWRK  , ONLY : NPCKGPTRAJ
USE YOMVAR   , ONLY : NSIM4D
USE YEMIOS   , ONLY : NIOGPNH   ,NPCKFGN ,NEXPBGN
USE YEMGNHB  , ONLY : GPNHBUF   ,NLENGNB ,NSTAGNB
USE QASSET   , ONLY : ESIG
USE YOMLUN   , ONLY : NULOUT
USE PTRSLB1  , ONLY : RPARSL1
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMFFTTC , ONLY : RBASCOTC ,RBASSITC
USE YOMFOUTC , ONLY : RFORAB3C ,RFORAB4C ,RFORAB6C ,RFORAB3N ,&
           &RFORAB4N ,RFORAB6N ,RFORAT1C ,RFORAT2C ,RFORAT3C ,&
           &RFORAT4C ,RFORAT5C ,RFORAT1N ,RFORAT2N ,RFORAT3N ,&
           &RFORAT4N ,RFORAT5N ,RFOCOR   ,RFOAC
USE YOMRCOEF , ONLY : LRCOEF   ,LIORC
USE YOMSPTC  , ONLY : SPAC


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KBLOCKS
INTEGER_M :: KOBB1
INTEGER_M :: KSLB1
INTEGER_M :: KSLB2
INTEGER_M :: KWORK




CHARACTER*9 CDCONF
CHARACTER*1 CLCONF
REAL_B, ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:)
REAL_B, ALLOCATABLE :: ZPERTTSG(:), ZPERTTS(:)
REAL_B :: PSLBUF1(NPROMA,NFLDSLB1,KSLB1)
REAL_B :: PSLBUF2(NPROMA,NFLDSLB2,KSLB2)
REAL_B :: POBBUF1(NPROMA,NFLDOBB1,KOBB1)
REAL_B :: POBBUF5(NPROMA,NFLDOBB1,KOBB1)
REAL_B :: ZOBBUF1(NASLB1,NFLDOBB1,NMESSP)
REAL_B :: ZOBBUF5(NASLB1,NFLDOBB1,NMESSP)
REAL_B :: ZWORK(KWORK)
REAL_B :: ZGT0(NPROMA,NGT0+NFGPUA,KBLOCKS)
REAL_B :: ZGT1(NPROMA,NGT1+NFGPUA,KBLOCKS)
REAL_B :: ZGT5(NPROMA,NG3D5*NFLEVG+NG2D5,KBLOCKS)
REAL_B,ALLOCATABLE :: ZGTC(:,:,:)
REAL_B :: ZPARITY(NFLDOBB1)
REAL_B ,ALLOCATABLE :: ZGPNH (:,:,:)
REAL_B ,ALLOCATABLE :: ZGPNH5(:,:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAC, IAT0, IAT1, IAT5, IBL, IBLTC, ICEND, ICENDE, ICOR,&
             &ICSTA, IDIVT0, IDIVT5, IDUM, IEND, IENDROW, &
             &IENDROWL, IEXPB, IFLDSFLT, IFLDSFLTTC, IFLDSGT0, &
             &IFLDSGT5, IFLDSGTC, IFLDST1, IGL3, IGL4, IGLN, IGLX, &
             &IGPN3Y, IGPN3Y5, IGPNGL, IGPNGL5, IGPNGM, &
             &IGPNGM5, IGPNH, IGPNH5, IGPNRR, IGPNRR5, &
             &IGPNWW, IGPNWW5, IGPTOT, IGPTOTA, IGPTRAJ, IGPTRAJFLDS, IGT1, IHVT0, &
             &IHVT0L, IHVT0M, IHVT5, IHVT5L, IHVT5M, IIFLDSFLTTC, &
             &IIFLDSGT1, IIFLDSGTC, IIT0, IIT0L, IIT0M, &
             &IIT1, IIT5, IIT5L, IIT5M, ILT0, ILT0L, ILT0M, &
             &ILT1, ILT5, ILT5L, ILT5M, IMLAT, IMLATLAG, &
             &INHD, INUL, IO3T0, IO3T0L, IO3T0M, IO3T1, &
             &IO3T5, IO3T5L, IO3T5M, IOFF, IOFFS, IPCT, &
             &IPTX, IQT0, IQT0L, IQT0M, IQT1, IQT5, IQT5L, &
             &IQT5M, IRAB3C, IRAB3N, IRAB4C, IRAB4N, IRAB6C, &
             &IRAB6N, IRAT1C, IRAT1N, IRAT2C, IRAT2N, IRAT3C, &
             &IRAT3N, IRAT4C, IRAT4N, IRAT5C, IRAT5N, ISPD0, &
             &ISPD0L, ISPD0M, ISPD1, ISPD5, ISPD5L, ISPD5M, &
             &ISPT0, ISPT0L, ISPT0M, ISPT1, ISPT5, ISPT5L, &
             &ISPT5M, IST, ISTROW, ISTROWL, ISVD0, ISVD0L, &
             &ISVD0M, ISVD1, ISVD5, ISVD5L, ISVD5M, ISVT0, &
             &ISVT0L, ISVT0M, ISVT1, ISVT5, ISVT5L, ISVT5M, &
             &ITT0, ITT0L, ITT0M, ITT1, ITT5, ITT5L, ITT5M, &
             &IUT0, IUT0L, IUT1, IUT5, IUT5L, IVORT0, IVORT5, &
             &IVT0, IVT0L, IVT1, IVT5, IVT5L, IWORDS, &
             &JBLK, JKGLO, JLAT, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D, LLDERR, LLINC, LLIOGPN, LLNSIA, LLNSIN

!     LOCAL REAL SCALARS
REAL_B :: ZZZ

INTERFACE
#include "sc2wrg.h"
#include "sc2rdg.h"
END INTERFACE

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------
!*       1.1.1 INITIAL SETUP
INHD=0
ZGT0=_ZERO_
ZGT1=_ZERO_
LLNSIA=LNHDYN.AND.NSITER > 0.AND.NCURRENT_ITER == 0
LLNSIN=LNHDYN.AND.CDCONF(4:4) == 'S'
IF (LNHDYN) THEN
  ALLOCATE(ZGPNH (NPROMA,NFGPNH,KBLOCKS))
  ALLOCATE(ZGPNH5(NPROMA,NFGPNH,KBLOCKS))
  IGPNH= 1
  IGPN3Y = IGPNH
  IGPNRR = IGPN3Y+NFLEVG
  IGPNGL = IGPNRR+NFLEVG
  IGPNGM = IGPNGL+NFLEVG
  IGPNWW = IGPNGM+NFLEVG
  ZGPNH=_ONE_
  IGPNH5= 1
  IGPN3Y5 = IGPNH5
  IGPNRR5 = IGPN3Y5+NFLEVG
  IGPNGL5 = IGPNRR5+NFLEVG
  IGPNGM5 = IGPNGL5+NFLEVG
  IGPNWW5 = IGPNGM5+NFLEVG
  ZGPNH5=_ONE_
  INHD=1
ENDIF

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

LLINC=.FALSE.

!*       1.1.2   CONDITIONNAL ARRAYS ALLOCATION FOR TRANSMISSION COEFFICIENTS.

IF (LRETCFOU.OR.LRCOEF.OR.LIORC) THEN
  ALLOCATE(ZGTC(NPROMA,NGTC,1))
ELSE
  ALLOCATE(ZGTC(NPROMA,NGTC,KBLOCKS))
ENDIF

!*       1.2   LOOP CONTROL
121 CONTINUE
IF (LMESSP) THEN
  IMLAT=1
  IMLATLAG=0
ELSE
  IMLAT=INCINT(MLAT,1)
  IMLATLAG=0
ENDIF

!    -------------------------------------------------------------------
!*       2.   TRAJECTORY HANDLING, READ IN FOURIER DATA, DO INVERSE FFT.
!             ----------------------------------------------------------

IF(IMLAT <= NSLBR) THEN
  IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
    IF(CDCONF(5:5) /= 'L') THEN
      IF(CDCONF(3:3) == 'A') THEN
        CLCONF='C'
      ELSE
        CLCONF='D'
      ENDIF
      IF( LTRAJGP )THEN
        IF( NG3D0 /= NG3D5.OR. NG2D0 /= NG2D5 )THEN
          WRITE(NULOUT,'("SCAN2MTL:FIELD NUMBER PROBLEM")')
          WRITE(NULOUT,'("SCAN2MTL:NG3D0,NG3D5=",2(2X,I6))')NG3D0,NG3D5
          WRITE(NULOUT,'("SCAN2MTL:NG2D0,NG2D5=",2(2X,I6))')NG2D0,NG2D5
          CALL ABOR1('SCAN2MTL:FIELD NUMBER PROBLEM')
        ENDIF

!             retrieve grid-point trajectory

        IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5

        IF (NPCKGPTRAJ == 1) THEN
          ZGT5(:,1:IGPTRAJFLDS,:)=GPTRAJ(:,1:IGPTRAJFLDS,:,NSTEP)
        ELSEIF (NPCKGPTRAJ == 2) THEN
          IWORDS=NPROMA*IGPTRAJFLDS
          DO JBLK=1,NGPBLKS
            IEXPB=7    ! Not used on Fujitsu
            CALL EXPAND21(IWORDS,GPTRAJPK(1,JBLK,NSTEP),&
             &ZGT5(1,1,JBLK),IEXPB,1)
          ENDDO
        ELSE
          CALL ABOR1('SCAN2MDM: NPCKGPTRAJ > 2 NOT ALLOWED')
        ENDIF

        ISTROW=NGPSTROW
        IENDROW=NGPENDROW
      ELSE
        CALL FTINVH(CLCONF,IMLAT,LLDERR,LRETC,ZWORK,KWORK,ZGT5,&
         &ZGTC,ISTROW,&
         &IENDROW,NG3D5*NFLEVL+NG2D5*NPSP,&
         &NG3D5*NFLEVG+NG2D5,KBLOCKS)
      ENDIF
    ENDIF

    IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == 'P') THEN
      CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LRETC,ZWORK,KWORK,&
       &ZGT0,ZGTC,&
       &ISTROW,IENDROW,NG3D0*NFLEVL+NG2D0*NPSP,&
       &NGT0+NFGPUA,KBLOCKS)
       IF (LIDMODEL .AND. CDCONF(6:6)=='V') THEN
         IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5
         GPDEPART(:,1:IGPTRAJFLDS,:) = ZGT0(:,1:IGPTRAJFLDS,:)
       ENDIF
    ELSEIF (CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D') THEN
      CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LRETC,ZWORK,KWORK,&
       &ZGT5,ZGTC,&
       &ISTROW,IENDROW,NG3D5*NFLEVL+NG2D5*NPSP,&
       &NG3D5*NFLEVG+NG2D5,KBLOCKS)
    ELSEIF (CDCONF(3:3) == '1') THEN
      CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LRETC,ZWORK,KWORK,&
       &ZGT1,ZGTC,&
       &ISTROW,IENDROW,NG3D1*NFLEVL+NG2D1*NPSP,&
       &NGT1+NFGPUA,KBLOCKS)
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!              ----------------------

CALL GSTATS(34,0)

!*       3.1   COMPARISON WITH OBSERVATIONS.

!                  NOT DONE IN SCAN2MTL

IF (LMESSP) THEN
  IGPTOTA=NGPTOTA
  IGPTOT=NGPTOT
ELSE
  IGPTOTA=NPROMA
  IGPTOT=NPROMA
ENDIF

IF(IMLAT <= NSLBR) THEN
  IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN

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

    CALL SC2CGAPTC(LRCOEF,LIORC,LRETC,.FALSE.,LRETCFOU,.FALSE. &
     &,IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N &
     &,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C &
     &,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N &
     &,ICOR,IAC &
     &,IFLDSGTC)
    IFLDSFLTTC=IFLDSGTC

!*       3.24  READ NON HYDROSTATIC GRIDPOINT FILE

    IF (LLNSIN .AND. .NOT. LRUBC) THEN
      DO JKGLO=1,IGPTOT,NPROMA
        ICENDE=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1

        IPCT = IMLAT
        LLIOGPN = .FALSE.
        IF (LMESSP) THEN
          IST =1
          IEND=ICENDE
        ELSE
          IST =NCIST(ISTROW)
          IEND=NCIEND(IENDROW)
        ENDIF
        CALL SC2RDG(NPROMA,IPCT,NFGPNH,NIOGPNH,NDGSA &
         &,GPNHBUF,NLENGNB,NSTAGNB(IPCT),JKGLO,LLIOGPN &
         &,IST,IEND,NPCKFGN,NEXPBGN,ZGPNH(1,IGPNH,IBL))
      ENDDO
    ENDIF

!*       3.2   NON-LAGGED PART OF GRID-POINT COMPUTATIONS

    IF(CDCONF(4:4) /= '0')THEN
      IF (LMESSP) THEN
        IOFFS=0
      ELSE
        IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
      ENDIF
!     IF(LNEGHYP.AND..NOT.LL2D) THEN
!       CALL QNEGHYPTL(ISTROW,IENDROW,QT0,TT0,SPT0,QT5,TT5,SPT5)
!       CALL QNEGHYP(ISTROW,IENDROW,QT5,TT5,SPT5)
!     ENDIF

      IF (LMESSP.AND.LSLAG) THEN
        IF (.NOT.ALLOCATED(ZSLBUF1))ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
        IF (NSLPAD > 0) ZSLBUF1(:,:)=HUGE(ZZZ)
        IF (.NOT.ALLOCATED(ZSLBUF1AUX))ALLOCATE (ZSLBUF1AUX(NPROMA,NFLDSLB1))
      ENDIF

      DO JKGLO=1,IGPTOTA,NPROMA
        ICEND=MIN(NPROMA,IGPTOTA-JKGLO+1)
        ICENDE=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IF(LRETCFOU.OR.LRCOEF.OR.LIORC) THEN
          IBLTC=1
        ELSE
          IBLTC=IBL
        ENDIF
        IOFF=IOFFS+JKGLO

!       * IGL3: first DM-local lat index of the current NPROMA-packet.
        IF (LMESSP) THEN
          IGL3=NGPLAT(IOFF)-NFRSTLOFF
        ELSE
          IGL3=ISTROW
        ENDIF
!       * IGL4: last DM-local lat index of the current NPROMA-packet.
        IF (LMESSP) THEN
          IGL4=NGPLAT(ICEND+JKGLO-1)-NFRSTLOFF
        ELSE
          IGL4=IENDROW
        ENDIF

        IF (.NOT.LL2D) THEN
          IF (IENDROW >= NDGUNL.AND.ISTROW <= NDGUXL.AND.&
           &CDCONF(4:4) /= 'S' ) THEN
            IF (LMESSP.AND.LSLAG) THEN
              CALL CPGTL(CDCONF(4:4),LRETCFOU,LRETC&
               &,ISTROW,IENDROW,IGL3,IGL4,IOFF&
               &,ICEND,JKGLO,ICENDE,KSLB1,KSLB2&
               &,ZSLBUF1AUX,PSLBUF2&
               &,RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF)&
               &,RATATH(IOFF),RATATX(IOFF),OROG(IOFF),OROGL(IOFF)&
               &,OROGM(IOFF),OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF)&
               &,RBASCOTC(1,IOFF),RBASSITC(1,IOFF)&
               &,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL),ZGT0(1,IUT0,IBL)&
               &,ZGT0(1,IVT0,IBL)  ,ZGT0(1,ITT0,IBL)  ,ZGT0(1,IQT0,IBL)&
               &,ZGT0(1,IO3T0,IBL) ,ZGT0(1,ISVT0,IBL),ZGT0(1,ISPT0,IBL)&
               &,ZGT0(1,ISPD0,IBL) ,ZGT0(1,ISVD0,IBL)&
               &,ZGT0(1,IUT0L,IBL) ,ZGT0(1,IVT0L,IBL),ZGT0(1,ITT0L,IBL)&
               &,ZGT0(1,IQT0L,IBL) ,ZGT0(1,IO3T0L,IBL)&
               &,ZGT0(1,ISVT0L,IBL),ZGT0(1,ISPT0L,IBL)&
               &,ZGT0(1,ISPD0L,IBL),ZGT0(1,ISVD0L,IBL)&
               &,ZGT0(1,ITT0M,IBL),ZGT0(1,IQT0M,IBL),ZGT0(1,IO3T0M,IBL)&
               &,ZGT0(1,ISVT0M,IBL),ZGT0(1,ISPT0M,IBL)&
               &,ZGT0(1,ISPD0M,IBL),ZGT0(1,ISVD0M,IBL)&
               &,ZGT5(1,IVORT5,IBL),ZGT5(1,IDIVT5,IBL),ZGT5(1,IUT5,IBL)&
               &,ZGT5(1,IVT5,IBL)  ,ZGT5(1,ITT5,IBL)  ,ZGT5(1,IQT5,IBL)&
               &,ZGT5(1,IO3T5,IBL) ,ZGT5(1,ISVT5,IBL),ZGT5(1,ISPT5,IBL)&
               &,ZGT5(1,ISPD5,IBL) ,ZGT5(1,ISVD5,IBL)&
               &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL),ZGT5(1,ITT5L,IBL)&
               &,ZGT5(1,IQT5L,IBL) ,ZGT5(1,IO3T5L,IBL)&
               &,ZGT5(1,ISVT5L,IBL),ZGT5(1,ISPT5L,IBL)&
               &,ZGT5(1,ISPD5L,IBL),ZGT5(1,ISVD5L,IBL)&
               &,ZGT5(1,ITT5M,IBL),ZGT5(1,IQT5M,IBL),ZGT5(1,IO3T5M,IBL)&
               &,ZGT5(1,ISVT5M,IBL),ZGT5(1,ISPT5M,IBL)&
               &,ZGT5(1,ISPD5M,IBL),ZGT5(1,ISVD5M,IBL)&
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
              DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
                ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
              ENDDO
            ELSE
              CALL CPGTL(CDCONF(4:4),LRETCFOU,LRETC&
               &,ISTROW,IENDROW,IGL3,IGL4,IOFF&
               &,ICEND,JKGLO,ICENDE,KSLB1,KSLB2&
               &,PSLBUF1,PSLBUF2&
               &,RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF)&
               &,RATATH(IOFF),RATATX(IOFF),OROG(IOFF),OROGL(IOFF)&
               &,OROGM(IOFF),OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF)&
               &,RBASCOTC(1,IOFF),RBASSITC(1,IOFF)&
               &,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL),ZGT0(1,IUT0,IBL)&
               &,ZGT0(1,IVT0,IBL)  ,ZGT0(1,ITT0,IBL)  ,ZGT0(1,IQT0,IBL)&
               &,ZGT0(1,IO3T0,IBL) ,ZGT0(1,ISVT0,IBL),ZGT0(1,ISPT0,IBL)&
               &,ZGT0(1,ISPD0,IBL) ,ZGT0(1,ISVD0,IBL)&
               &,ZGT0(1,IUT0L,IBL) ,ZGT0(1,IVT0L,IBL),ZGT0(1,ITT0L,IBL)&
               &,ZGT0(1,IQT0L,IBL) ,ZGT0(1,IO3T0L,IBL)&
               &,ZGT0(1,ISVT0L,IBL),ZGT0(1,ISPT0L,IBL)&
               &,ZGT0(1,ISPD0L,IBL),ZGT0(1,ISVD0L,IBL)&
               &,ZGT0(1,ITT0M,IBL),ZGT0(1,IQT0M,IBL),ZGT0(1,IO3T0M,IBL)&
               &,ZGT0(1,ISVT0M,IBL),ZGT0(1,ISPT0M,IBL)&
               &,ZGT0(1,ISPD0M,IBL),ZGT0(1,ISVD0M,IBL)&
               &,ZGT5(1,IVORT5,IBL),ZGT5(1,IDIVT5,IBL),ZGT5(1,IUT5,IBL)&
               &,ZGT5(1,IVT5,IBL)  ,ZGT5(1,ITT5,IBL)  ,ZGT5(1,IQT5,IBL)&
               &,ZGT5(1,IO3T5,IBL) ,ZGT5(1,ISVT5,IBL),ZGT5(1,ISPT5,IBL)&
               &,ZGT5(1,ISPD5,IBL) ,ZGT5(1,ISVD5,IBL)&
               &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL),ZGT5(1,ITT5L,IBL)&
               &,ZGT5(1,IQT5L,IBL) ,ZGT5(1,IO3T5L,IBL)&
               &,ZGT5(1,ISVT5L,IBL),ZGT5(1,ISPT5L,IBL)&
               &,ZGT5(1,ISPD5L,IBL) ,ZGT5(1,ISVD5L,IBL)&
               &,ZGT5(1,ITT5M,IBL),ZGT5(1,IQT5M,IBL),ZGT5(1,IO3T5M,IBL)&
               &,ZGT5(1,ISVT5M,IBL),ZGT5(1,ISPT5M,IBL)&
               &,ZGT5(1,ISPD5M,IBL) ,ZGT5(1,ISVD5M,IBL)&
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
               &,ZGTC(1,IRAB3C,IBL),ZGTC(1,IRAB4C,IBL)&
               &,ZGTC(1,IRAB6C,IBL),ZGTC(1,IRAB3N,IBL)&
               &,ZGTC(1,IRAB4N,IBL),ZGTC(1,IRAB6N,IBL)&
               &,ZGTC(1,IRAT1C,IBL),ZGTC(1,IRAT2C,IBL)&
               &,ZGTC(1,IRAT3C,IBL),ZGTC(1,IRAT4C,IBL)&
               &,ZGTC(1,IRAT5C,IBL),ZGTC(1,IRAT1N,IBL)&
               &,ZGTC(1,IRAT2N,IBL),ZGTC(1,IRAT3N,IBL)&
               &,ZGTC(1,IRAT4N,IBL),ZGTC(1,IRAT5N,IBL)&
               &,ZGTC(1,ICOR,IBL),ZGTC(1,IAC,IBL))
            ENDIF
            IF (LLNSIA) THEN
              IPCT=IMLAT
              LLIOGPN = .FALSE.
              CALL ESTRCPTL(ISTROW,IENDROW,1,ICENDE &
               &,ZGT0(1,ISPD0,IBL),ZGT0(1,ISVD0,IBL)&
               &,ZGT0(1,ISPD0L,IBL),ZGT0(1,ISPD0M,IBL)&
               &,ZGT0(1,ISVD0L,IBL)&
               &,ZGT5(1,ISPD5,IBL),ZGT5(1,ISVD5,IBL)&
               &,ZGT5(1,ISPD5L,IBL),ZGT5(1,ISPD5M,IBL)&
               &,ZGT5(1,ISVD5L,IBL)&
               &,ZGPNH(1,IGPN3Y,IBL)&
               &,ZGPNH(1,IGPNRR,IBL),ZGPNH(1,IGPNGL,IBL)&
               &,ZGPNH(1,IGPNGM,IBL),ZGPNH(1,IGPNWW,IBL)&
               &,ZGPNH5(1,IGPN3Y5,IBL)&
               &,ZGPNH5(1,IGPNRR5,IBL)&
               &,ZGPNH5(1,IGPNGL5,IBL)&
               &,ZGPNH5(1,IGPNGM5,IBL)&
               &,ZGPNH5(1,IGPNWW5,IBL))
              IF (LMESSP) THEN
                IST  = 1
                IEND = ICENDE
              ELSE
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)
              ENDIF
              CALL SC2WRG(NPROMA,IPCT,NFGPNH,NIOGPNH,NDGSA &
               &,GPNHBUF,NLENGNB,NSTAGNB(IPCT),JKGLO,LLIOGPN &
               &,IST,IEND,NPCKFGN,NEXPBGN &
               &,ZGPNH(1,IGPNH,IBL))
            ENDIF
          ENDIF
          IF (IENDROW >= NDGUNL.AND.ISTROW <= NDGUXL.AND.LLNSIN) THEN
            CALL GNHSIMTL(ISTROW,IENDROW,1,ICEND,JKGLO,KSLB2 &
             &,GM(IOFF),OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
             &,OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF)&
             &,ZGT0(1,IUT0,IBL),ZGT0(1,IVT0,IBL),ZGT0(1,ITT0,IBL)&
             &,ZGT0(1,ISVD0,IBL),ZGT0(1,ISPT0,IBL)&
             &,ZGPNH(1,IGPN3Y,IBL)&
             &,ZGPNH(1,IGPNRR,IBL),ZGPNH(1,IGPNGL,IBL)&
             &,ZGPNH(1,IGPNGM,IBL),ZGPNH(1,IGPNWW,IBL)&
             &,PSLBUF2 &
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,IUT0L,IBL) ,ZGT0(1,IVT0L,IBL)&
             &,ZGT5(1,IUT5,IBL) ,ZGT5(1,IVT5,IBL) ,ZGT5(1,ITT5,IBL)&
             &,ZGT5(1,ISVD5,IBL) ,ZGT5(1,ISPT5,IBL)&
             &,ZGPNH5(1,IGPN3Y5,IBL)&
             &,ZGPNH5(1,IGPNRR5,IBL),ZGPNH5(1,IGPNGL5,IBL)&
             &,ZGPNH5(1,IGPNGM5,IBL),ZGPNH5(1,IGPNWW5,IBL)&
             &,ZGT5(1,IVORT5,IBL) ,ZGT5(1,IDIVT5,IBL)&
             &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL) )
          ENDIF
        ELSE
          IF (LMESSP.AND.LSLAG) THEN
            CALL CPG2TL(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO &
             &,KSLB1,KSLB2,ZSLBUF1AUX,PSLBUF2 &
             &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
             &,GOMVRL(IOFF),GOMVRM(IOFF)&
             &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
             &,ZGT0(1,IUT0,IBL)  ,ZGT0(1,IVT0,IBL)&
             &,ZGT0(1,IUT0L,IBL) ,ZGT0(1,IVT0L,IBL)&
             &,ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,ISPT0,IBL)&
             &,ZGT0(1,ISPT0L,IBL)&
             &,ZGT0(1,ISPT0M,IBL)&
             &,ZGT5(1,IUT5,IBL)  ,ZGT5(1,IVT5,IBL)&
             &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL)&
             &,ZGT5(1,IDIVT5,IBL)&
             &,ZGT5(1,IVORT5,IBL),ZGT5(1,ISPT5,IBL)&
             &,ZGT5(1,ISPT5L,IBL)&
             &,ZGT5(1,ISPT5M,IBL))
!          move data from blocked form to latitude (NASLB1) form
            DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
              ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
            ENDDO
          ELSE
            CALL CPG2TL(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO &
             &,KSLB1,KSLB2,PSLBUF1,PSLBUF2 &
             &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
             &,GOMVRL(IOFF),GOMVRM(IOFF)&
             &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
             &,ZGT0(1,IUT0,IBL)  ,ZGT0(1,IVT0,IBL)&
             &,ZGT0(1,IUT0L,IBL) ,ZGT0(1,IVT0L,IBL)&
             &,ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,ISPT0,IBL)&
             &,ZGT0(1,ISPT0L,IBL)&
             &,ZGT0(1,ISPT0M,IBL)&
             &,ZGT5(1,IUT5,IBL)  ,ZGT5(1,IVT5,IBL)&
             &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL)&
             &,ZGT5(1,IDIVT5,IBL)&
             &,ZGT5(1,IVORT5,IBL),ZGT5(1,ISPT5,IBL)&
             &,ZGT5(1,ISPT5L,IBL)&
             &,ZGT5(1,ISPT5M,IBL))
          ENDIF
        ENDIF
        IF(CDCONF(6:6) == 'V') THEN
          IF(LOBSTL) THEN
            IF(LNEGHYP)THEN
              CALL QNEGHYPTL(ISTROW,IENDROW,1,ICEND &
               &,ZGT0(1,IQT0,IBL),ZGT0(1,ITT0,IBL)&
               &,ZGT0(1,ISPT0,IBL)&
               &,ZGT5(1,IQT5,IBL),ZGT5(1,ITT5,IBL)&
               &,ZGT5(1,ISPT5,IBL))
            ENDIF
          ELSE
            CALL ADD5T0G(IFLDSGT5,IFLDSGT0,ISTROW,IENDROW,1,ICEND &
             &,ZGT5(1,1,IBL),ZGT0(1,1,IBL))
            IF(LNEGHYP) THEN
!              extra security for q
              CALL QNEGHYP(ISTROW,IENDROW,1,ICEND &
               &,ZGT0(1,IQT0,IBL),ZGT0(1,ITT0,IBL)&
               &,ZGT0(1,ISPT0,IBL))
            ENDIF
          ENDIF
        ENDIF
      ENDDO

!*       3.25  DISTRIBUTED MEMORY : SEMI-LAGRANGIAN COMMUNICATION

      IF (LSLAG.AND.LMESSP) THEN
        IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
        IF (NPROC > 1) THEN
          CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
           &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
           &NFLDSLB1,LLINC,ZSLBUF1)
        ENDIF
        CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
         &NFLDSLB1,ZSLBUF1,RPARSL1)
      ENDIF

!*       3.3    POST EVENTS.

      IF(LMLTSK.AND.NSLWIDE /= 0) THEN
        DO JLAT=ISTROW,IENDROW
          CALL EVPOST(NSC2EV(JLAT))
        ENDDO
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*       3.4   LAGGED PART, WAIT EVENTS.

IF(CDCONF(4:4) /= '0')THEN
  IF (LMESSP) THEN
    IMLATLAG=IMLAT
  ELSE
    IMLATLAG=IMLAT-NSLWIDE
  ENDIF
  IF(IMLATLAG >= NDGSA.AND.IMLATLAG <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(4,IMLATLAG) == 1) THEN
      IF(LMESSP)THEN
        ISTROWL=1
        IENDROWL=NULTPP(MYSETW)
      ELSE
        ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
        IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
      ENDIF
      IF(LMLTSK.AND.NSLWIDE /= 0) THEN
        IF(LSLAG) THEN
          IGLN=1
          IGLX=MIN(NDGL,IENDROWL+NSLWIDE)
        ELSE
          IGLN=1
          IGLX=MIN(NDGL,IENDROWL)
        ENDIF
        DO JLAT = IGLN,IGLX
          CALL EVWAIT(NSC2EV(JLAT))
        ENDDO
      ENDIF

      IF (LLNSIN) THEN
        ZGT1=_ZERO_
      ENDIF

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
      ENDIF
      IF( NFPASS > 0 ) THEN
        ISVT1   = IPTX +NFLEVG
      ELSE
        ISVT1   = NUNDEFLD
      ENDIF
      IFLDST1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

!*       3.5   LAGGED PART OF GRIDPOINT COMPUTATIONS.

      IF (LMESSP) THEN
        IOFFS=0
      ELSE
        IOFFS=NSTAGP(NSLBCT(1,IMLATLAG))-1
      ENDIF
      DO JKGLO=1,IGPTOTA,NPROMA
        ICEND=MIN(NPROMA,IGPTOTA-JKGLO+1)
        ICENDE=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=IOFFS+JKGLO
        IF(.NOT.LL2D) THEN
          IF (IENDROWL >= NDGUNL.AND.ISTROWL <= NDGUXL.AND.&
           &CDCONF(4:4) /= 'S' ) THEN
            IF (LMESSP.AND.LSLAG) THEN
              CALL CPGLAGTL(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO,ICENDE &
               &,NASLB1,ZSLBUF1,KSLB2,PSLBUF2,RCORI(IOFF),GEMU(IOFF)&
               &,GELAM(IOFF),GESLO(IOFF),GECLO(IOFF)&
               &,GM(IOFF),OROG(IOFF)&
               &,GNORDL(IOFF),GNORDM(IOFF),GSQM2(IOFF)&
               &,RCOLON(IOFF),RSILON(IOFF)&
               &,RINDX(IOFF),RINDY(IOFF)&
               &,ZGT1(1,IUT1,IBL),ZGT1(1,IVT1,IBL)&
               &,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)&
               &,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)&
               &,ZGT1(1,ISPT1,IBL),ZGT1(1,ISPD1,IBL),ZGT1(1,ISVD1,IBL) )
            ELSE
              CALL CPGLAGTL(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO,ICENDE &
               &,NPROMA,PSLBUF1,KSLB2,PSLBUF2,RCORI(IOFF),GEMU(IOFF)&
               &,GELAM(IOFF),GESLO(IOFF),GECLO(IOFF)&
               &,GM(IOFF),OROG(IOFF)&
               &,GNORDL(IOFF),GNORDM(IOFF),GSQM2(IOFF)&
               &,RCOLON(IOFF),RSILON(IOFF)&
               &,RINDX(IOFF),RINDY(IOFF)&
               &,ZGT1(1,IUT1,IBL),ZGT1(1,IVT1,IBL)&
               &,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)&
               &,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)&
               &,ZGT1(1,ISPT1,IBL)&
               &,ZGT1(1,ISPD1,IBL),ZGT1(1,ISVD1,IBL) )
            ENDIF
          ELSEIF (IENDROWL >= NDGUNL.AND.ISTROWL <= NDGUXL.AND.LLNSIN ) THEN
            CALL GNHSIMLAGTL(ISTROWL,IENDROWL,1,ICEND,JKGLO &
             &,KSLB2,PSLBUF2,ZGT1(1,ISPD1,IBL)&
             &,ZGT1(1,ISPT1,IBL))
          ENDIF
        ELSE
          IF (LMESSP.AND.LSLAG) THEN
            CALL CPG2LGTL(CDCONF(4:4),ISTROWL,IENDROWL,ICEND &
             &,JKGLO,KSLB2,NASLB1,ZSLBUF1,PSLBUF2,GM(IOFF)&
             &,GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
             &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)&
             &,GNORDM(IOFF),RCOLON(IOFF),RSILON(IOFF)&
             &,RINDX(IOFF),RINDY(IOFF)&
             &,ZGT1(1,IUT1,IBL),ZGT1(1,IVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL))
          ELSE
            CALL CPG2LGTL(CDCONF(4:4),ISTROWL,IENDROWL,ICEND &
             &,JKGLO,KSLB2,NPROMA,PSLBUF1,PSLBUF2,GM(IOFF)&
             &,GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
             &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)&
             &,GNORDM(IOFF),RCOLON(IOFF),RSILON(IOFF)&
             &,RINDX(IOFF),RINDY(IOFF)&
             &,ZGT1(1,IUT1,IBL),ZGT1(1,IVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL))
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDIF


IF (LSLAG.AND.LMESSP) THEN
  IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
ENDIF

!    -------------------------------------------------------------------
!*    4. NORM LOCALIZATION
!        -----------------

IF(CDCONF(5:5) == 'L')THEN
  IMLATLAG=IMLAT
  IF(IMLATLAG >= NDGSA.AND.IMLATLAG <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(4,IMLATLAG) == 1) THEN
      IF(LMESSP)THEN
        ISTROWL=1
        IENDROWL=NULTPP(MYSETW)
      ELSE
        ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
        IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
      ENDIF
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
      IFLDST1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

      IF (LMESSP) THEN
        IOFFS=0
        IGPTOT=NGPTOT
        ICSTA=1
      ELSE
        IOFFS=NSTAGP(ISTROWL)-1
        IGPTOT=NSTABUF(IENDROWL)+NLOENG(IENDROWL)+2
        ICSTA=NSTABUF(ISTROWL)
      ENDIF
      DO JKGLO=1,IGPTOT,NPROMA
        ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=IOFFS+JKGLO
        CALL LCNORGGTL (ICSTA,ICEND &
         &,GELAM(IOFF),GELAT(IOFF),GM(IOFF)&
         &,ZGT0(1,IUT0,IBL) ,ZGT0(1,IVT0,IBL) ,ZGT0(1,ITT0,IBL)&
         &,ZGT0(1,IQT0,IBL) ,ZGT0(1,ISPT0,IBL)&
         &,ZGT1(1,IUT1,IBL) ,ZGT1(1,IVT1,IBL) ,ZGT1(1,ITT1,IBL)&
         &,ZGT1(1,IQT1,IBL) ,ZGT1(1,ISPT1,IBL))
      ENDDO

    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       5.    GRID POINT CALCULATIONS FOR ANALYSIS
!              -------------------------------------

IF(CDCONF(6:6) /= '0')THEN

!*       5.1   COMPARISON WITH OBSERVATIONS.

  IF (CDCONF(6:6) == 'V') THEN
    IF (IMLAT >= NDGSA .AND. IMLAT <= NSLBR) THEN
      IF (LMESSP.OR.NSLBCT(3,IMLAT)  ==  1) THEN

!*       5.1.1 NON-LAGGED PART OF COMPUTATIONS


        IF (LIDMODEL) THEN
          IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5
          ZGT0(:,1:IGPTRAJFLDS,:) = GPDEPART(:,1:IGPTRAJFLDS,:)
        ENDIF

        IF (LMESSP) THEN
          IOFFS=0
        ELSE
          IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
        ENDIF
        DO JKGLO=1,IGPTOT,NPROMA
          ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IOFF=IOFFS+JKGLO
          IF (LOBS) THEN
            IF (IENDROW >= NDGUN.AND.ISTROW <= NDGUX) THEN
              IF(CDCONF(4:4) == '0')   THEN
!CC               IF(LNEGHYP)  THEN
!CC                 CALL QNEGHYPTL(ISTROW,IENDROW,QT0,TT0,SPT0
!CC  S                            ,QT5,TT5,SPT5)
!CC                 CALL QNEGHYP(ISTROW,IENDROW,QT5,TT5,SPT5)
!CC               ENDIF
                IF(LOBSTL) THEN
                  IF(LNEGHYP)THEN
                    CALL QNEGHYPTL(ISTROW,IENDROW,1,ICEND &
                     &,ZGT0(1,IQT0,IBL),ZGT0(1,ITT0,IBL)&
                     &,ZGT0(1,ISPT0,IBL)&
                     &,ZGT5(1,IQT5,IBL),ZGT5(1,ITT5,IBL)&
                     &,ZGT5(1,ISPT5,IBL))
                  ENDIF
                ELSE
                  CALL ADD5T0G(IFLDSGT5,IFLDSGT0,&
                   &ISTROW,IENDROW,1,ICEND,&
                   &ZGT5(1,1,IBL),ZGT0(1,1,IBL))
                  IF(LNEGHYP) THEN
!              extra security for q
                    CALL QNEGHYP(ISTROW,IENDROW,1,ICEND &
                     &,ZGT0(1,IQT0,IBL),ZGT0(1,ITT0,IBL)&
                     &,ZGT0(1,ISPT0,IBL))
                  ENDIF
                ENDIF
              ENDIF
              IF(LOBSTL)THEN
!                 Grab & fill trajectory buffers first
!                 Only needs to be done once when GOM5 arrys kept
                IF (.NOT.LMESSP.OR.NSIM4D == 0) THEN
                  CALL COBS(ISTROW,IENDROW,1,ICEND,JKGLO,.TRUE.&
                   &,KOBB1,POBBUF5,GNORDL(IOFF),GNORDM(IOFF)&
                   &,ESIG(1,IOFF)&
                   &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
                   &,ZGT5(1,IUT5,IBL),ZGT5(1,IVT5,IBL)&
                   &,ZGT5(1,ITT5,IBL),ZGT5(1,IQT5,IBL)&
                   &,ZGT5(1,IO3T5,IBL),ZGT5(1,ISPT5,IBL)&
                   &,ZGT5(1,ILT5,IBL),ZGT5(1,IIT5,IBL)&
                   &,ZGT5(1,IAT5,IBL))
                ENDIF

!                 fill perturbation buffers later
                CALL COBSTL(ISTROW,IENDROW,1,ICEND,JKGLO &
                 &,KOBB1,POBBUF1,GNORDL(IOFF),GNORDM(IOFF)&
                 &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
                 &,ZGT0(1,IUT0,IBL),ZGT0(1,IVT0,IBL)&
                 &,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)&
                 &,ZGT0(1,IO3T0,IBL),ZGT0(1,ISPT0,IBL)&
                 &,ZGT0(1,ILT0,IBL),ZGT0(1,IIT0,IBL)&
                 &,ZGT0(1,IAT0,IBL))
              ELSE
!                 Do COBS on X5+X0 arrays = X+dX
                CALL COBS(ISTROW,IENDROW,1,ICEND,JKGLO,.TRUE.&
                 &,KOBB1,POBBUF1,GNORDL(IOFF),GNORDM(IOFF)&
                 &,ESIG(1,IOFF)&
                 &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
                 &,ZGT0(1,IUT0,IBL),ZGT0(1,IVT0,IBL)&
                 &,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)&
                 &,ZGT0(1,IO3T0,IBL),ZGT0(1,ISPT0,IBL)&
                 &,ZGT0(1,ILT0,IBL),ZGT0(1,IIT0,IBL)&
                 &,ZGT0(1,IAT0,IBL))
              ENDIF
            ENDIF
          ENDIF
        ENDDO

        IF (LMLTSK  .AND.  NSLWIDE /= 0) THEN
          DO JLAT = ISTROW,IENDROW
            CALL EVPOST(NSC2EVO(JLAT))
          ENDDO
        ENDIF

!*    5.1.2      DISTRIBUTED MEMORY : SEMI-LAGRANGIAN COMMUNICATION

        IF (LMESSP) THEN
          CALL SLADD3P(NFLDOBB1,POBBUF1,ZOBBUF1)

          IF (NPROC > 1) THEN
            CALL GSTATS(34,2)
            CALL GSTATS(84,0)
            CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
             &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,&
             &NSLCOMM,NFLDOBB1,LLINC,ZOBBUF1)
            CALL GSTATS(84,1)
            CALL GSTATS(34,3)
          ENDIF

          ZPARITY(1:2*NFLEVG) = -1
          ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1
          CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
           &NFLDOBB1,ZOBBUF1,ZPARITY)
        ENDIF

        IF (LMESSP.AND.LOBSTL.AND.NSIM4D == 0) THEN
          CALL SLADD3P(NFLDOBB1,POBBUF5,ZOBBUF5)

          IF (NPROC > 1) THEN
            CALL GSTATS(34,2)
            CALL GSTATS(84,0)
            CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
             &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,&
             &NSLCOMM,NFLDOBB1,LLINC,ZOBBUF5)
            CALL GSTATS(84,1)
            CALL GSTATS(34,3)
          ENDIF

          ZPARITY(1:2*NFLEVG) = -1
          ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1
          CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
           &NFLDOBB1,ZOBBUF5,ZPARITY)
        ENDIF
      ENDIF
    ENDIF

!*       5.2   GRID PONT CALCULATIONS FOR SIGMA_B OR SIGMA_A

  ELSEIF (CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B') THEN
    IF (LMESSP) THEN
      IMLATLAG=IMLAT
    ELSE
      IMLATLAG=IMLAT-NSLWIDE
    ENDIF
    IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
      IF (LMESSP.OR.NSLBCT(4,IMLATLAG)  ==  1) THEN
      IF(LMESSP)THEN
        ISTROWL=1
        IENDROWL=NULTPP(MYSETW)
      ELSE
        ISTROWL = MAX(1,NSLBCT(1,IMLATLAG))
        IENDROWL= MIN(NDGL,NSLBCT(2,IMLATLAG))
      ENDIF
        IF (LMESSP) THEN
          IOFFS=0
        ELSE
          IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
        ENDIF
        ALLOCATE(ZPERTTSG(NDGLG*NDLON))
        ALLOCATE(ZPERTTS(IGPTOT))
        CALL GASDEV(ZPERTTSG,NDGLG*NDLON)
        ZPERTTS(1:IGPTOT)=ZPERTTSG(NUNIQUEGP(1:IGPTOT))
        DEALLOCATE(ZPERTTSG)
        DO JKGLO=1,IGPTOT,NPROMA
          ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IOFF=IOFFS+JKGLO
          CALL VEC2GP (CDCONF(6:6),ISTROWL,IENDROWL,ICEND,JKGLO &
           &,ZGT0(1,IUT0,IBL),ZGT0(1,IVT0,IBL)&
           &,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)&
           &,ZGT0(1,IVORT0,IBL),ZGT0(1,IO3T0,IBL),ZGT0(1,ISPT0,IBL)&
           &,ZGT5(1,IUT5,IBL),ZGT5(1,IVT5,IBL)&
           &,ZGT5(1,ITT5,IBL),ZGT5(1,IQT5,IBL)&
           &,ZGT5(1,IVORT5,IBL),ZGT5(1,IO3T5,IBL)&
           &,ZGT5(1,ISPT5,IBL),OROG(IOFF),ZPERTTS(IOFF))
        ENDDO
        DEALLOCATE(ZPERTTS)
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*       5.3   COMPARISON WITH OBSERVATIONS, LAGGED PART.

CALL GSTATS(34,1)

!*       5.3.1 ALLOCATE BUFFERS, WAIT EVENTS.

IF (CDCONF(6:6) == 'V') THEN
  IF (LMESSP) THEN
    IMLATLAG=IMLAT
  ELSE
    IMLATLAG=IMLAT-NSLWIDE
  ENDIF
  IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
    IF (LMESSP.OR.NSLBCT(4,IMLATLAG)  ==  1) THEN
      IF(LMESSP)THEN
        ISTROWL=1
        IENDROWL=NULTPP(MYSETW)
      ELSE
        ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
        IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
      ENDIF
      IF (LMLTSK .AND. NSLWIDE /= 0) THEN
        DO JLAT=MAX(1,ISTROWL-NSLWIDE),MIN(NDGL,IENDROWL+NSLWIDE)
          CALL EVWAIT(NSC2EVO(JLAT))
        ENDDO
      ENDIF

!*       5.3.2 LAGGED PART OF COMPUTATIONS.

      IF (LOBS) THEN
        IF (IENDROWL >= NDGUN.AND.ISTROWL <= NDGUX) THEN
          IF(LOBSTL)THEN
!               Interpolate trajectory into GOMU5 arrays first, keep buffers
            IF (LMESSP) THEN
              IF (NSIM4D == 0) THEN
                CALL COBSLAG(ISTROWL,IENDROWL,NASLB1,.TRUE.,NMESSP,ZOBBUF5)
              ENDIF
            ELSE
              CALL COBSLAG(ISTROWL,IENDROWL,NPROMA,.TRUE.,KOBB1,POBBUF5)
            ENDIF
!               Interpolate perturbation into GOMU arrays, release buffers
            IF (LMESSP) THEN
              CALL COBSLAG(ISTROWL,IENDROWL,NASLB1,.FALSE.,NMESSP,ZOBBUF1)
            ELSE
              CALL COBSLAG(ISTROWL,IENDROWL,NPROMA,.FALSE.,KOBB1,POBBUF1)
            ENDIF
          ELSE
!               Interpolate X5+X0 into GOMU arrays, release buffers
            IF (LMESSP) THEN
              CALL COBSLAG(ISTROWL,IENDROWL,NASLB1,.FALSE.,NMESSP,ZOBBUF1)
            ELSE
              CALL COBSLAG(ISTROWL,IENDROWL,NPROMA,.FALSE.,KOBB1,POBBUF1)
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       6.    DIRECT FOURIER TRANSFORMS AND WRITE OUT FOURIER DATA
!              ----------------------------------------------------

IF(CDCONF(7:7) /= '0')THEN
  IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
    IF (LMESSP.OR.NSLBCT(4,IMLATLAG)  ==  1) THEN
      IIFLDSGT1=IFLDST1
      IIFLDSGTC=IFLDSGTC
      IIFLDSFLTTC=IFLDSFLTTC
    ELSE
      IIFLDSGT1=1
      IIFLDSGTC=1
      IIFLDSFLTTC=1
    ENDIF
  ELSE
    IIFLDSGT1=1
    IIFLDSGTC=1
    IIFLDSFLTTC=1
  ENDIF
  CALL FTDIRH(CDCONF,IMLATLAG,LWRTC,ISTROWL,IENDROWL,&
   &IIFLDSGT1,IIFLDSGTC,IIFLDSFLTTC,&
   &NGT1+NFGPUA,KBLOCKS,KWORK,ZGT1,ZGTC)
ENDIF

!    -------------------------------------------------------------------
!*       7.    LOOP CONTROL
!              ------------

IF(IMLATLAG < NSLBR) GO TO 121

!    -------------------------------------------------------------------
!*       8.    DESALLOCATIONS
!              --------------

IF (ALLOCATED(ZGPNH))  DEALLOCATE(ZGPNH )
IF (ALLOCATED(ZGPNH5)) DEALLOCATE(ZGPNH5)
IF (ALLOCATED(ZGTC))   DEALLOCATE(ZGTC)

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE SCAN2MTL
