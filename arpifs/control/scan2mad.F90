SUBROUTINE SCAN2MAD(CDCONF,KWORK,KSLB1,KSLB2,PSLBUF1,PSLBUF2,KBLOCKS, &
 & KOBB1,POBBUF1)

!**** *SCAN2MAD* - Multi tasking interface to computations in grid-point space

!     Purpose. Multi tasking interface to computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MAD(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KWORK  - size of work array for F.T.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------   SC2CGAPTC - compute pointers for gridpoint array
!                              corresponding to radiation coefficients
!                  FTINVH  - inverse Fourier tranform
!                  CPGAD   - non-lagged part of grid point computations
!                  CPG2AD  - non-lagged part of grid point computations (2D)
!                  CPGLGAD - lagged part of grid point computations
!                  CPG2LGAD- lagged part of grid point computations (2D)
!                  POS     - post-processing
!                  COBSAD  - non-lagged part of obs. computations
!                  COBSLGAD- lagged part of obs. computations
!                  FTDIRH  - direct Fourier transform
!                  QNEGHYP - confine humidity to physical quantity
!                  QNEGHYPAD - confine humidity to physical quantity adjoint

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-04-01
!        Bill Heckley and Mats Hamrud - 31:03:92 io schem
!        Drasko Vasiljevic and Mats Hamrud - 31:03:92 io schem
!        Laurent Labbe - 15:04:93 orography as control var. (SC2CGAP,CPG2AD)
!        Mats hamrud   - 93-11-19 (use only one Fourier file)
!        J.N.Thepaut - 94-05-18 Humidity control in var. job
!        Mats Hamrud - 94-11-02 New transform for Jb computaions
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        F.Bouttier 95-12-07 change COBSLAGAD interface
!        Modified 96-02-20 L. Isaksen  : Message passing option added
!        Modified 97-04-04 M. Janiskova : spectral transforms for rad.coef.
!        Modified 97-12-18 E. Holm: Ozone included in Eulerian model
!                                   for data assimilation
!        Modified 98-03-04 C. Temperton : bugfix for adjoint of SWE
!        Modified 98-01-21 K. YESSAD : add dummy arguments to SLEXTPOLAD.
!        Modified 98-10-22 C. Temperton : adjoint of semi-Lagrangian SWE
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified 98-10-27 G. Mozdzynski : load grid-point trajectory
!        Modified 99-01-26 C. Temperton : NTRSLTYPE=2
!        Modified 99-02-01 M. Charron : non-hydrostatic
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-03-18 C. Temperton: Add code for the case
!                                        (LMESSP.AND.LSLAG)
!        Modified 99-08    D.Salmond   : Remove NSLBCT for LMESSP=.TRUE.
!        Modified 99-10-19 C. Temperton : adjoint of 3D semi-Lagrangian !!
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NFLEVL   ,NFLEVG   ,&
           &NFTHER   ,NFPASS   ,NPROMA   ,NFGPUA   ,NGTC     ,&
           &NG2D5    ,NG3D5    ,NGT0     ,NGT1     ,LSPQ     ,&
           &LSPO3    ,NG2D0    ,NG3D0    ,NGPBLKS  ,&
           &NDGSAG   ,NDGENG   ,NUNDEFLD
USE YOMCT0   , ONLY : NCONF    ,NMESSP   ,LMLTSK   ,NPROC,&
           &LOBS     ,LMESSP   ,LRETC    ,LRUBC    ,LSLAG    ,&
           &LRETCFOU
USE YOMCT1   , ONLY : LTRAJGP
USE YOMCT3   , ONLY : NSTEP
USE YOMMUL   , ONLY : MLAT
USE YOMJG    , ONLY : MAPMOCV
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NSC2EV   ,NSC2EVO  ,&
           &NSLWIDE  ,NFLDSLB2 ,NFLDOBB1 ,NSLBR    ,NFLDSLB1
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RATATH   ,RATATX   ,&
           &NLOENG   ,NSTAGP   ,NGPTOT   ,RINDX    ,RINDY
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
           &GELAT    ,GECLO    ,GESLO    ,GM       ,GNORDL   ,&
           &GNORDM   ,OROG     ,OROGL    ,OROGM    ,NGPLAT   ,&
           &GOMVRL   ,GOMVRM   ,OROGLL   ,OROGMM   ,OROGLM
USE YOMGC5   , ONLY : OROG5    ,OROG5L   ,OROG5M
USE YOMGT5B  , ONLY : GPTRAJ   ,GPTRAJPK ,NGPSTROW ,NGPENDROW
USE YOMGT0B  , ONLY : GPDEPART
USE YOMRINC  , ONLY : LNEGHYP
USE YOMMP    , ONLY : NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,&   
            &NSLPROCS,NSLMPBUFSZ,NSLRPT   ,NSLSPT   ,NSLSENDPOS,&
            &NSLRECVPOS,NSENDPTR,NRECVPTR ,NSLCOMM  ,NSLCORE  ,&
            &NPSP   ,MYSETW     ,NULTPP   ,MYPROC   ,NSLPAD   ,&
            &MYFRSTACTLAT ,MYLSTACTLAT ,NFRSTLOFF
USE YOMVWRK  , ONLY : NPCKGPTRAJ
USE YOMLUN   , ONLY : NULOUT
USE YOMTRSL  , ONLY : NTRSLTYPE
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
REAL_B, ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:)
REAL_B :: PSLBUF1(NPROMA,NFLDSLB1,KSLB1)
REAL_B :: PSLBUF2(NPROMA,NFLDSLB2,KSLB2)
REAL_B :: POBBUF1(NPROMA,NFLDOBB1,KOBB1)
REAL_B :: ZOBBUF1(NASLB1,NFLDOBB1,NMESSP)
CHARACTER*1 CLCONF
REAL_B :: ZWORK(KWORK)
!     REAL ZQT5(NPROMA,NFLEVG)
!     REAL ZTT5(NPROMA,NFLEVG)
REAL_B :: ZGT0(NPROMA,NGT0+NFGPUA,KBLOCKS)
REAL_B :: ZGT1(NPROMA,NGT1+NFGPUA,KBLOCKS)
REAL_B :: ZGT5(NPROMA,NG3D5*NFLEVG+NG2D5,KBLOCKS)
REAL_B,ALLOCATABLE :: ZGTC(:,:,:)
REAL_B :: ZPARITY(NFLDOBB1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAC, IAT0, IAT1, IAT5, IBL, IBLTC, ICEND, ICOR,&
             &ICSTA, IDIVT0, IDIVT1, IDIVT5, IDUM, IENDROW, &
             &IENDROWL, IEXPB, IFLDSFLT, IFLDSGT0, IFLDSGT1, &
             &IFLDSGT5, IFLDSGTC, IFLDSLB1, IGPTOT, IGPTRAJ, &
             &IGPTRAJFLDS, IGT1, IHVT0, IHVT0L, IHVT0M, IHVT5, IHVT5L, &
             &IHVT5M, IIT0, IIT0L, IIT0M, IIT1, IIT5, IIT5L, &
             &IIT5M, ILT0, ILT0L, ILT0M, ILT1, ILT5, ILT5L, &
             &ILT5M, IMLAT, IMLATLAG, INUL, IO3T0, IO3T0L, &
             &IO3T0M, IO3T1, IO3T5, IO3T5L, IO3T5M, IOFF, &
             &IOFFS, IORT0, IORT0L, IORT0M, IPTX, IQT0, &
             &IQT0L, IQT0M, IQT1, IQT5, IQT5L, IQT5M, IRAB3C, &
             &IRAB3N, IRAB4C, IRAB4N, IRAB6C, IRAB6N, IRAT1C, &
             &IRAT1N, IRAT2C, IRAT2N, IRAT3C, IRAT3N, IRAT4C, &
             &IRAT4N, IRAT5C, IRAT5N, ISPD0, ISPD0L, ISPD0M, &
             &ISPT0, ISPT0L, ISPT0M, &
             &ISPT1, ISPT5, ISPT5L, ISPT5M, &
             &ISVD0, ISVD0M, ISVD5, ISVD5L, ISVD5M, &
             &ISVT0, ISVT0L, ISVT0M, ISVT1, ISVT5, ISVT5L, &
             &ISVT5M, ITT0, ITT0L, ITT0M, ITT1, ITT5, ITT5L, &
             &ITT5M, IUT0, IUT0L, IUT1, IUT5, IUT5L, IVORT0, &
             &IVORT1, IVORT5, IVT0, IVT0L, IVT1, IVT5, &
             &ILSB, ILFB, JGLLOC, IST, IEND, &
             &IVT5L, IWORDS, JBLK, JKGLO, JLAT, JROF, &
             &IGL3, IGL4, &
             &ISPD1, ISPD5, ISPD5L, &
             &ISPD5M,ISTROW, ISTROWL, ISVD0L, &
             &ISVD1

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D, LLALT0, LLDERR, LLINC

!     LOCAL REAL SCALARS
REAL_B :: ZZZ

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------

!*       1.1.1 INITIAL SETUP

IF(CDCONF(3:3) == 'B' .OR. CDCONF(3:3) == 'D')  THEN
  LLDERR=.FALSE.
ELSE
  LLDERR=.TRUE.
ENDIF
IF(NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
   &NCONF/10 == 32.OR.NCONF/10 == 42.OR.&
   &NCONF/10 == 52.OR.NCONF/10 == 62.OR.&
   &NCONF/10 == 82) THEN
  LL2D=.TRUE.
ELSE
  LL2D=.FALSE.
ENDIF


!*       1.1.2   CONDITIONNAL ARRAYS ALLOCATION FOR TRANSMISSION COEFFICIENTS.

IF (LRETCFOU.OR.LRCOEF.OR.LIORC) THEN
  ALLOCATE(ZGTC(NPROMA,NGTC,1))
ELSE
  ALLOCATE(ZGTC(NPROMA,NGTC,KBLOCKS))
ENDIF

!*       1.2   LOOP CONTROL
121 CONTINUE

LLALT0=.FALSE.
IF(LMESSP) THEN
  IMLATLAG=1
ELSE
  IMLATLAG=INCINT(MLAT,1)
ENDIF

IF (LMESSP.AND.LSLAG) THEN
  IF (.NOT.ALLOCATED(ZSLBUF1)) THEN
    ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
    IF (NSLPAD > 0) THEN
      ZSLBUF1(:,:)=HUGE(ZZZ)
      ILSB=MAX(NDGSAG,MYFRSTACTLAT-NSLWIDE)-NFRSTLOFF
      ILFB=MIN(NDGENG,MYLSTACTLAT +NSLWIDE)-NFRSTLOFF
      DO JGLLOC=ILSB,ILFB
        IF (NLOENG(JGLLOC+NFRSTLOFF) == NSLONL(JGLLOC)) THEN
          IST =NSLOFF(JGLLOC)
          IEND=NSLOFF(JGLLOC)+NSLONL(JGLLOC)+2
        ELSE
          IST =NSLOFF(JGLLOC)+1
          IEND=NSLOFF(JGLLOC)+NSLONL(JGLLOC)
        ENDIF
        ZSLBUF1(IST:IEND,:)=_ZERO_
      ENDDO
    ELSE
      ZSLBUF1(:,:)=_ZERO_
    ENDIF
  ENDIF
  IF (.NOT.ALLOCATED(ZSLBUF1AUX)) THEN
    ALLOCATE (ZSLBUF1AUX(NPROMA,NFLDSLB1))
  ENDIF
ENDIF

!!!! ------ extra stuff for adjoint of S/L ------ !!!!

IF (LSLAG) THEN
  IF(LMESSP) THEN
    IMLAT=1
  ELSE
    IMLAT=IMLATLAG+NSLWIDE
  ENDIF

!    -------------------------------------------------------------------
!*       0.    TRAJECTORY HANDLING.
!              --------------------

  IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
      IF(CDCONF(4:4) /= '0'.OR.(CDCONF(6:6) == 'V'.AND.LNEGHYP)) THEN

        IF(CDCONF(3:3) == 'A') THEN
          CLCONF='C'
        ELSE
          CLCONF='D'
        ENDIF
        IF (NTRSLTYPE <= 1) THEN
!             Some trajectory computations will be done again
!             in CPG25/CPG5 - data required.
          IF( LTRAJGP )THEN
            IF( NG3D0 /= NG3D5.OR. NG2D0 /= NG2D5 )THEN
              WRITE(NULOUT,'("SCAN2MAD:FIELD NUMBER PROBLEM")')
              WRITE(NULOUT,'("SCAN2MAD:NG3D0,NG3D5=",2(2X,I6))')NG3D0,NG3D5
              WRITE(NULOUT,'("SCAN2MAD:NG2D0,NG2D5=",2(2X,I6))')NG2D0,NG2D5
              CALL ABOR1('SCAN2MAD:FIELD NUMBER PROBLEM')
            ENDIF
            IGPTRAJ=NG3D5*NFLEVG+NG2D5
            ZGT5(:,1:IGPTRAJ,:)=GPTRAJ(:,1:IGPTRAJ,:,NSTEP)
            ISTROW=NGPSTROW
            IENDROW=NGPENDROW
          ELSE
            CALL FTINVH(CLCONF,IMLAT,LLDERR,LRETC,ZWORK,KWORK,ZGT5,&
             &ZGTC,ISTROW,IENDROW,&
             &NG3D5*NFLEVL+NG2D5*NPSP,NG3D5*NFLEVG+NG2D5,     &
             &KBLOCKS)
          ENDIF
        ELSEIF (NTRSLTYPE == 2) THEN
!             CPG25/CPG5 will read the saved semi-Lagrangian buffer
!             information and refill the buffers directly.
          IF(LMESSP)THEN
            ISTROW=1
            IENDROW=NULTPP(MYSETW)
          ELSE
            ISTROW=MAX(1,NSLBCT(1,IMLAT))
            IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDIF

!*       4.1   NON-LAGGED PART OF COMPUTATIONS

  IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
      IF(CDCONF(4:4) /= '0')THEN

!*       4.2   POST EVENTS.

        IF(LMLTSK.AND.NSLWIDE /= 0) THEN
          DO JLAT=MAX(1,ISTROW-NSLWIDE),MIN(NDGL,IENDROW+NSLWIDE)
            CALL EVWAIT(NSC2EV(JLAT))
          ENDDO
        ENDIF

        CALL SC2CGAP(IVORT5,IDIVT5,IUT5,IVT5,IUT5L,IVT5L &
         &,IHVT5,ITT5,IQT5,IO3T5,ILT5,IIT5,ISPD5,ISVD5 &
         &,IHVT5L,ITT5L,IQT5L,IO3T5L,ILT5L,IIT5L,ISPD5L,ISVD5L &
         &,IHVT5M,ITT5M,IQT5M,IO3T5M,ILT5M,IIT5M,ISPD5M,ISVD5M &
         &,ISVT5,ISVT5L,ISVT5M,ISPT5,ISPT5L,ISPT5M,INUL,IAT5,INUL &
         &,INUL,INUL,IFLDSGT5,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)
        IF (LMESSP) THEN
          IOFFS=0
          IGPTOT=NGPTOT
        ELSE
          IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
          IGPTOT=NPROMA
        ENDIF
        DO JKGLO=1,IGPTOT,NPROMA
          ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IOFF=IOFFS+JKGLO
          IF (LMESSP) THEN
            ZSLBUF1AUX(:,:)=_ZERO_
            IF (LL2D) THEN
              CALL CPG25(CDCONF(4:4),ISTROW,IENDROW &
               &,ICEND,JKGLO,KSLB2,ZSLBUF1AUX,PSLBUF2 &
               &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
               &,GOMVRL(IOFF),GOMVRM(IOFF)&
               &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
               &,ZGT5(1,IUT5,IBL)  ,ZGT5(1,IVT5,IBL)&
               &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL)&
               &,ZGT5(1,IDIVT5,IBL),ZGT5(1,IVORT5,IBL)&
               &,ZGT5(1,ISPT5,IBL) ,ZGT5(1,ISPT5L,IBL)&
               &,ZGT5(1,ISPT5M,IBL))
            ELSE
              CALL CPG5(CDCONF(4:4),ISTROW,IENDROW &
               &,ICEND,JKGLO,KSLB2,ZSLBUF1AUX,PSLBUF2)
            ENDIF
!          move data from blocked form to latitude (NASLB1) form
            DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
              ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
            ENDDO
          ELSE
            IF (LL2D) THEN
              CALL CPG25(CDCONF(4:4),ISTROW,IENDROW,IDUM,1 &
               &,KSLB2,PSLBUF1,PSLBUF2 &
               &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
               &,GOMVRL(IOFF),GOMVRM(IOFF)&
               &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
               &,ZGT5(1,IUT5,IBL)  ,ZGT5(1,IVT5,IBL)&
               &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL)&
               &,ZGT5(1,IDIVT5,IBL),ZGT5(1,IVORT5,IBL)&
               &,ZGT5(1,ISPT5,IBL) ,ZGT5(1,ISPT5L,IBL)&
               &,ZGT5(1,ISPT5M,IBL))
            ELSE
              CALL CPG5(CDCONF(4:4),ISTROW,IENDROW &
               &,IDUM,1,KSLB2,PSLBUF1,PSLBUF2)
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDIF
  ENDIF

!     This is necessary because CPG2LGAD repeats some interpolations
!     on the trajectory data!
  IF (LMESSP) THEN
    IFLDSLB1=NFLDSLB1/2
    IF (NPROC > 1) THEN      !!!! ?????
      LLINC=.FALSE.
      CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
       &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
       &IFLDSLB1,LLINC,ZSLBUF1(1,IFLDSLB1+1))
    ENDIF
    CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
     &IFLDSLB1,ZSLBUF1(1,IFLDSLB1+1),RPARSL1(IFLDSLB1+1))
  ENDIF

ENDIF


!!!! ------ end of extra stuff ----- !!!!


IF(LMESSP) THEN
  IMLAT=1
ELSEIF(CDCONF(6:6) /= '0') THEN
  IF (CDCONF(6:6) == 'G' .OR.CDCONF(6:6) == 'W' .OR. CDCONF(6:6) == 'X') THEN
    IMLAT=IMLATLAG
  ELSEIF (CDCONF(6:6) == 'C' .OR. CDCONF(6:6) == 'V' .OR.&
   &CDCONF(6:6) == 'P' .OR. CDCONF(6:6) == 'Q' .OR.&
   &CDCONF(6:6) == 'F') THEN
    IMLAT=IMLATLAG-NSLWIDE
  ELSE
    IMLAT=0
  ENDIF
ELSEIF (CDCONF(5:5) == 'L') THEN
  IMLAT=IMLATLAG
ELSE
  IMLAT=IMLATLAG-NSLWIDE
ENDIF

!    -------------------------------------------------------------------
!*       0.    TRAJECTORY HANDLING.
!              --------------------

IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR.AND.&
   &.NOT.(LSLAG.AND.LMESSP.AND.NTRSLTYPE <= 1)) THEN
!       (If LSLAG.AND.LMESSP.AND.NTRSLTYPE.LE.1 then this has
!       already been done)
  IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
    IF(CDCONF(4:4) /= '0'.OR.(CDCONF(6:6) == 'V'.AND.LNEGHYP)) THEN

      IF(CDCONF(3:3) == 'A') THEN
        CLCONF='C'
      ELSE
        CLCONF='D'
      ENDIF
      IF( LTRAJGP )THEN
        IF( NG3D0 /= NG3D5.OR. NG2D0 /= NG2D5 )THEN
          WRITE(NULOUT,'("SCAN2MAD:FIELD NUMBER PROBLEM")')
          WRITE(NULOUT,'("SCAN2MAD:NG3D0,NG3D5=",2(2X,I6))')NG3D0,NG3D5
          WRITE(NULOUT,'("SCAN2MAD:NG2D0,NG2D5=",2(2X,I6))')NG2D0,NG2D5
          CALL ABOR1('SCAN2MAD:FIELD NUMBER PROBLEM')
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
         &ZGTC,ISTROW,IENDROW,&
         &NG3D5*NFLEVL+NG2D5*NPSP,NG3D5*NFLEVG+NG2D5,&
         &KBLOCKS)
      ENDIF
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       7.    DIRECT FOURIER TRANSFORMS AND WRITE OUT FOURIER DATA
!              ----------------------------------------------------

IF(CDCONF(7:7) /= '0')THEN
  IF(IMLATLAG >= NDGSA.AND.IMLATLAG <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(4,IMLATLAG) == 1) THEN
      IFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
      CALL FTDIRHAD(CDCONF,IMLATLAG,ISTROWL,IENDROWL,&
       &IFLDSGT1,KBLOCKS,ZWORK,KWORK,ZGT1)
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       6.    GRID POINT CALCULATIONS FOR ANALYSIS
!              ------------------------------------

IGT1     = 1
IUT1     = IGT1
IVT1     = IUT1 +NFLEVG
ISPT1    = IVT1 +NFLEVG
ITT1     = ISPT1+1
IPTX     = ITT1
IF( LSPQ ) THEN
  IQT1   = IPTX +NFLEVG
  IPTX   = IQT1
ELSE
  IQT1   = NUNDEFLD
ENDIF
IF( LSPO3 ) THEN
  IO3T1  = IPTX +NFLEVG
  IPTX   = IO3T1
ELSE
  IO3T1  = NUNDEFLD
ENDIF
IF( NFPASS > 0 ) THEN
  ISVT1    = IPTX +NFLEVG
ELSE
  ISVT1    = NUNDEFLD
ENDIF
ISPD1    = 1
ISVD1    = 1
IFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

IF(CDCONF(6:6) /= '0')THEN

!*       6.0   COMPUTE ADRESSES

  IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
      IF(LMESSP)THEN
        ISTROW=1
        IENDROW=NULTPP(MYSETW)
      ELSE
        ISTROW=MAX(1,NSLBCT(1,IMLAT))
        IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
      ENDIF
      CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
       &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
       &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
       &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
       &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IAT0,INUL,INUL &
       &,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

      ZGT0(:,:,:)=_ZERO_
      LLALT0=.TRUE.
    ENDIF
  ENDIF

!*       6.1   COMPARISON WITH OBSERVATIONS.

  IF(CDCONF(6:6) == 'V' .OR. CDCONF(6:6) == 'F') THEN
    IF(IMLATLAG >= NDGSA.AND.IMLATLAG <= NSLBR) THEN
      IF(LMESSP.OR.NSLBCT(4,IMLATLAG) == 1) THEN
        IF(LMESSP)THEN
          ISTROWL=1
          IENDROWL=NULTPP(MYSETW)
        ELSE
          ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
          IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
        ENDIF

!*       6.1.1 LAGGED PART OF GRIDPOINT COMPUTATIONS.

        IF(LOBS)         THEN
          IF (LMESSP) THEN
            ZOBBUF1(:,:,:) = _ZERO_
            CALL COBSLAGAD(ISTROWL,IENDROWL,NASLB1,.FALSE.,NMESSP,ZOBBUF1)
          ELSE
            CALL COBSLAGAD(ISTROWL,IENDROWL,NPROMA,.FALSE.,KOBB1,POBBUF1)
          ENDIF
        ENDIF

!*       6.1.2 LAGGED PART, WAIT EVENTS.

        IF(LMLTSK.AND.NSLWIDE /= 0) THEN
          DO JLAT=MAX(1,ISTROWL),MIN(NDGL,IENDROWL)
            CALL EVPOST(NSC2EVO(JLAT))
          ENDDO
        ENDIF
        IF (LMESSP.AND.LOBS) THEN
          ZPARITY(1:2*NFLEVG) = -1
          ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1
          CALL SLEXTPOLAD(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
           &NFLDOBB1,ZOBBUF1,ZPARITY)
! COMMUNICATION NOT NEEDED ??
          CALL SLADD3PAD(NFLDOBB1,POBBUF1,ZOBBUF1)

        ENDIF
      ENDIF
    ENDIF

    CALL GSTATS(35,0)

!*       6.1.3 NON-LAGGED PART OF COMPUTATIONS

    IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
      IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
        IF(LMLTSK.AND.NSLWIDE /= 0) THEN

          DO JLAT=MAX(1,ISTROW-NSLWIDE),MIN(NDGL,IENDROW+NSLWIDE)
            CALL EVWAIT(NSC2EVO(JLAT))
          ENDDO
        ENDIF
        IF(LOBS) THEN
          IF (LMESSP) THEN
            IOFFS=0
            IGPTOT=NGPTOT
          ELSE
            IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
            IGPTOT=NPROMA
          ENDIF
          DO JKGLO=1,IGPTOT,NPROMA
            ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
            IBL=(JKGLO-1)/NPROMA+1
            IOFF=IOFFS+JKGLO
            CALL COBSAD(ISTROW,IENDROW,1,ICEND,JKGLO,KOBB1,POBBUF1 &
             &,GM(IOFF)&
             &,ZGT0(1,IUT0,IBL),ZGT0(1,IVT0,IBL)&
             &,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)&
             &,ZGT0(1,IO3T0,IBL),ZGT0(1,ISPT0,IBL)&
             &,ZGT0(1,ILT0,IBL),ZGT0(1,IIT0,IBL)&
             &,ZGT0(1,IAT0,IBL))

            IF(LNEGHYP) THEN
              CALL QNEGHYPAD(ISTROW,IENDROW,1,ICEND &
               &,ZGT0(1,IQT0,IBL),ZGT0(1,ITT0,IBL)&
               &,ZGT0(1,ISPT0,IBL)&
               &,ZGT5(1,IQT5,IBL),ZGT5(1,ITT5,IBL)&
               &,ZGT5(1,ISPT5,IBL))
            ENDIF
          ENDDO

          IF (LIDMODEL) THEN
            IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5
            GPDEPART(:,1:IGPTRAJFLDS,:) = GPDEPART(:,1:IGPTRAJFLDS,:) &
                                        &+ZGT0(:,1:IGPTRAJFLDS,:)
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDIF

!*       6.2   GRID PONT CALCULATIONS FOR JG

  IF (CDCONF(6:6) == 'G' .OR.&
   &CDCONF(6:6) == 'P' .OR. CDCONF(6:6) == 'Q' .OR.&
   &CDCONF(6:6) == 'W' .OR. CDCONF(6:6) == 'X') THEN
    CALL GSTATS(35,0)

    IF(IMLATLAG >= NDGSA.AND.IMLATLAG <= NSLBR) THEN
      IF(LMESSP.OR.NSLBCT(4,IMLATLAG) == 1) THEN

        IF(LMESSP)THEN
          ISTROWL=1
          IENDROWL=NULTPP(MYSETW)
        ELSE
          ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
          IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
        ENDIF

        IVORT1   = 1
        IDIVT1   = IVORT1+NFLEVG
        ISPT1    = IDIVT1+NFLEVG
        ITT1     = ISPT1 +1
        IPTX     = ITT1
        IF( LSPQ ) THEN
          IQT1   = IPTX  +NFLEVG
          IPTX   = IQT1
        ELSE
          IQT1   = NUNDEFLD
        ENDIF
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
        IFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
        IF (LMESSP) THEN
          IOFFS=0
          IGPTOT=NGPTOT
        ELSE
          IOFFS=NSTAGP(NSLBCT(1,IMLATLAG))-1
          IGPTOT=NPROMA
        ENDIF
        DO JKGLO=1,IGPTOT,NPROMA
          ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IOFF=IOFFS+JKGLO
          IF (CDCONF(6:6) == 'G' .OR. CDCONF(6:6) == 'W') THEN
            CALL JGNRAD (CDCONF(6:6),ISTROWL,IENDROWL,ICEND,JKGLO &
             &,GEMU(IOFF),MAPMOCV(IOFF)&
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)&
             &,ZGT0(1,IO3T0,IBL),ZGT0(1,ISVT0,IBL)&
             &,ZGT0(1,ISPT0,IBL)&
             &,ZGT1(1,IVORT1,IBL),ZGT1(1,IDIVT1,IBL)&
             &,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)&
             &,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL))
          ELSEIF (CDCONF(6:6) == 'X') THEN
            CALL JGNRIAD (ISTROWL,IENDROWL,ICEND,JKGLO &
             &,GEMU(IOFF),MAPMOCV(IOFF)&
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)&
             &,ZGT0(1,IO3T0,IBL),ZGT0(1,ISVT0,IBL)&
             &,ZGT0(1,ISPT0,IBL)&
             &,ZGT1(1,IVORT1,IBL),ZGT1(1,IDIVT1,IBL)&
             &,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)&
             &,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL))
          ELSEIF (CDCONF(6:6) == 'P'.OR.CDCONF(6:6) == 'Q') THEN
            CALL JBVCORG (CDCONF(6:6),ISTROWL,IENDROWL,ICEND &
             &,GELAM(IOFF),GELAT(IOFF)&
             &,ZGT1(1,IVORT1,IBL),ZGT1(1,IDIVT1,IBL)&
             &,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)&
             &,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL)&
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,ITT0,IBL),ZGT0(1,IQT0,IBL)&
             &,ZGT0(1,IO3T0,IBL),ZGT0(1,ISVT0,IBL)&
             &,ZGT0(1,ISPT0,IBL))
          ENDIF
        ENDDO

      ENDIF
    ENDIF
  ENDIF
ELSE
  CALL GSTATS(35,0)
ENDIF

!    -------------------------------------------------------------------
!*       5.    POST-PROCESSING and norm localization
!              -------------------------------------

IF(CDCONF(5:5) == 'L')THEN
  IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(4,IMLAT) == 1) THEN
      IF(LMESSP)THEN
        ISTROW=1
        IENDROW=NULTPP(MYSETW)
      ELSE
        ISTROW=MAX(1,NSLBCT(1,IMLAT))
        IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
      ENDIF

      CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
       &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
       &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
       &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
       &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IAT0,INUL,INUL &
       &,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

      ZGT0(:,:,:)=_ZERO_

      IF (LMESSP) THEN
        IOFFS=0
        IGPTOT=NGPTOT
        ICSTA=1
      ELSE
        IOFFS=NSTAGP(ISTROWL)-1
        IGPTOT=NSTABUF(IENDROWL)+NLOENG(IENDROWL)+2-NSTABUF(ISTROWL)+1
        ICSTA=NSTABUF(ISTROWL)
      ENDIF
      DO JKGLO=1,IGPTOT,NPROMA
        ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=IOFFS+JKGLO
        CALL LCNORGGAD (ICSTA,ICEND &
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
!*       4.    GRIDPOINT COMPUTATIONS.
!              ----------------------

IF(CDCONF(4:4) /= '0')THEN
  IF(IMLATLAG >= NDGSA.AND.IMLATLAG <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(4,IMLATLAG) == 1) THEN

!*       4.4   LAGGED PART OF GRIDPOINT COMPUTATIONS.

      IF (LMESSP) THEN
        IOFFS=0
        IGPTOT=NGPTOT
      ELSE
        IOFFS=NSTAGP(NSLBCT(1,IMLATLAG))-1
        IGPTOT=NPROMA
      ENDIF
      DO JKGLO=1,IGPTOT,NPROMA
        ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=IOFFS+JKGLO
        IF(.NOT.LL2D) THEN
          IF (LMESSP.AND.LSLAG) THEN
            CALL CPGLAGAD(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO,ICEND &
             &,KSLB2,NASLB1,ZSLBUF1,PSLBUF2 &
             &,RCORI(IOFF),GEMU(IOFF),GELAM(IOFF),GESLO(IOFF)&
             &,GECLO(IOFF),GM(IOFF),OROG(IOFF),GNORDL(IOFF)&
             &,GNORDM(IOFF),GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)&
             &,RINDX(IOFF),RINDY(IOFF)&
             &,ZGT1(1,IUT1,IBL) ,ZGT1(1,IVT1,IBL) ,ZGT1(1,ITT1,IBL)&
             &,ZGT1(1,IQT1,IBL) ,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL),ZGT1(1,ISPD1,IBL) ,ZGT1(1,ISVD1,IBL) )
          ELSE
            CALL CPGLAGAD(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO,ICEND &
             &,KSLB2,NPROMA,PSLBUF1,PSLBUF2 &
             &,RCORI(IOFF),GEMU(IOFF),GELAM(IOFF),GESLO(IOFF)&
             &,GECLO(IOFF),GM(IOFF),OROG(IOFF),GNORDL(IOFF)&
             &,GNORDM(IOFF),GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)&
             &,RINDX(IOFF),RINDY(IOFF)&
             &,ZGT1(1,IUT1,IBL) ,ZGT1(1,IVT1,IBL) ,ZGT1(1,ITT1,IBL)&
             &,ZGT1(1,IQT1,IBL) ,ZGT1(1,IO3T1,IBL),ZGT1(1,ISVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL),ZGT1(1,ISPD1,IBL) ,ZGT1(1,ISVD1,IBL) )
          ENDIF
        ELSE
          IF (LMESSP.AND.LSLAG) THEN
            CALL CPG2LGAD(CDCONF(4:4),ISTROWL,IENDROWL &
             &,ICEND,JKGLO,KSLB2,NASLB1,ZSLBUF1,PSLBUF2 &
             &,GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
             &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)&
             &,GNORDM(IOFF),RCOLON(IOFF),RSILON(IOFF)&
             &,RINDX(IOFF),RINDY(IOFF)&
             &,ZGT1(1,IUT1,IBL),ZGT1(1,IVT1,IBL)&
             &,ZGT1(1,ISPT1,IBL))
          ELSE
            CALL CPG2LGAD(CDCONF(4:4),ISTROWL,IENDROWL,ICEND &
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

!*       4.3   LAGGED PART WAIT EVENTS.

      IF(LMLTSK.AND.NSLWIDE /= 0) THEN
        DO JLAT=MAX(1,ISTROWL),MIN(NDGL,IENDROWL)
          CALL EVPOST(NSC2EV(JLAT))
        ENDDO
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*    4.35  DISTRIBUTED MEMORY : SEMI-LAGRANGIAN COMMUNICATION

IF (LSLAG.AND.LMESSP) THEN
  IFLDSLB1=NFLDSLB1/2
  CALL SLEXTPOLAD(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
   &IFLDSLB1,ZSLBUF1,RPARSL1)
  IF (NPROC > 1) THEN
    LLINC=.TRUE.
    CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLSPT,&
     &NSLRPT,NSLRECVPOS,NSLSENDPOS,NRECVPTR,NSENDPTR,NSLCOMM,&
     &IFLDSLB1,LLINC,ZSLBUF1)
  ENDIF
ENDIF

!*       4.1   NON-LAGGED PART OF COMPUTATIONS

IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
  IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
    IF(CDCONF(4:4) /= '0')THEN

!*       4.2   POST EVENTS.

      IF(.NOT.LLALT0) THEN

        CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
         &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
         &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
         &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
         &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,INUL,IAT0 &
         &,IORT0,IORT0L,IORT0M &
         &,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

        ZGT0(:,:,:)=_ZERO_
      ENDIF
      IF(LMLTSK.AND.NSLWIDE /= 0) THEN

        DO JLAT=MAX(1,ISTROW-NSLWIDE),MIN(NDGL,IENDROW+NSLWIDE)
          CALL EVWAIT(NSC2EV(JLAT))
        ENDDO
      ENDIF
      CALL SC2CGAP(IVORT5,IDIVT5,IUT5,IVT5,IUT5L,IVT5L &
       &,IHVT5,ITT5,IQT5,IO3T5,ILT5,IIT5,ISPD5,ISVD5 &
       &,IHVT5L,ITT5L,IQT5L,IO3T5L,ILT5L,IIT5L,ISPD5L,ISVD5L &
       &,IHVT5M,ITT5M,IQT5M,IO3T5M,ILT5M,IIT5M,ISPD5M,ISVD5M &
       &,ISVT5,ISVT5L,ISVT5M,ISPT5,ISPT5L,ISPT5M,INUL,IAT5,INUL &
       &,INUL,INUL,IFLDSGT5,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

      CALL SC2CGAPTC(LRCOEF,LIORC,LRETC,.FALSE.,LRETCFOU,.FALSE.&
       &,IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N &
       &,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C &
       &,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N &
       &,ICOR,IAC &
       &,IFLDSGTC)

      IF (LMESSP) THEN
        IOFFS=0
        IGPTOT=NGPTOT
      ELSE
        IOFFS=NSTAGP(NSLBCT(1,IMLAT))-1
        IGPTOT=NPROMA
      ENDIF
!           IF(LNEGHYP.AND..NOT.LL2D) THEN
!             CALL COPPZ(ISTROW,IENDROW,QT5,TT5,ZQT5,ZTT5)
!             CALL QNEGHYP(ISTROW,IENDROW,QT5,TT5,SPT5)
!           ENDIF
      DO JKGLO=1,IGPTOT,NPROMA
        ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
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

        IF(.NOT.LL2D) THEN
          IF (LMESSP.AND.LSLAG) THEN
!                 move data from blocked form to latitude (NASLB1) form
            DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
              ZSLBUF1AUX(JROF-JKGLO+1,:)=ZSLBUF1(NSLCORE(JROF),:)
            ENDDO
            CALL CPGAD(CDCONF(4:4),LRETCFOU,LRETC&
             &,ISTROW,IENDROW,IGL3,IGL4,IOFF&
             &,ICEND,JKGLO,ICEND,KSLB1,KSLB2,ZSLBUF1AUX,PSLBUF2&
             &,RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF)&
             &,RATATH(IOFF),RATATX(IOFF)&
             &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF),OROGLL(IOFF)&
             &,OROGMM(IOFF),OROGLM(IOFF)&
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
          ELSE
            CALL CPGAD(CDCONF(4:4),LRETCFOU,LRETC&
             &,ISTROW,IENDROW,IGL3,IGL4,IOFF&
             &,ICEND,JKGLO,ICEND,KSLB1,KSLB2,PSLBUF1,PSLBUF2&
             &,RCORI(IOFF),GM(IOFF),GEMU(IOFF),GELAM(IOFF)&
             &,RATATH(IOFF),RATATX(IOFF)&
             &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF),OROGLL(IOFF)&
             &,OROGMM(IOFF),OROGLM(IOFF)&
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
          ENDIF
        ELSE
          IF (LMESSP.AND.LSLAG) THEN
!                 move data from blocked form to latitude (NASLB1) form
            DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
              ZSLBUF1AUX(JROF-JKGLO+1,:)=ZSLBUF1(NSLCORE(JROF),:)
            ENDDO
            CALL CPG2AD(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO &
             &,KSLB1,KSLB2,ZSLBUF1AUX,PSLBUF2 &
             &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
             &,GOMVRL(IOFF),GOMVRM(IOFF)&
             &,OROG5(IOFF),OROG5L(IOFF),OROG5M(IOFF)&
             &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
             &,ZGT0(1,IUT0,IBL) ,ZGT0(1,IVT0,IBL)&
             &,ZGT0(1,IUT0L,IBL),ZGT0(1,IVT0L,IBL)&
             &,ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,ISPT0,IBL)&
             &,ZGT0(1,ISPT0L,IBL),ZGT0(1,ISPT0M,IBL)&
             &,ZGT5(1,IUT5,IBL)  ,ZGT5(1,IVT5,IBL)&
             &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL)&
             &,ZGT5(1,IDIVT5,IBL),ZGT5(1,IVORT5,IBL)&
             &,ZGT5(1,ISPT5,IBL) ,ZGT5(1,ISPT5L,IBL)&
             &,ZGT5(1,ISPT5M,IBL))
          ELSE
            CALL CPG2AD(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO &
             &,KSLB1,KSLB2,PSLBUF1,PSLBUF2 &
             &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
             &,GOMVRL(IOFF),GOMVRM(IOFF)&
             &,OROG5(IOFF),OROG5L(IOFF),OROG5M(IOFF)&
             &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
             &,ZGT0(1,IUT0,IBL) ,ZGT0(1,IVT0,IBL)&
             &,ZGT0(1,IUT0L,IBL),ZGT0(1,IVT0L,IBL)&
             &,ZGT0(1,IDIVT0,IBL)&
             &,ZGT0(1,IVORT0,IBL),ZGT0(1,ISPT0,IBL)&
             &,ZGT0(1,ISPT0L,IBL),ZGT0(1,ISPT0M,IBL)&
             &,ZGT5(1,IUT5,IBL)  ,ZGT5(1,IVT5,IBL)&
             &,ZGT5(1,IUT5L,IBL) ,ZGT5(1,IVT5L,IBL)&
             &,ZGT5(1,IDIVT5,IBL),ZGT5(1,IVORT5,IBL)&
             &,ZGT5(1,ISPT5,IBL) ,ZGT5(1,ISPT5L,IBL)&
             &,ZGT5(1,ISPT5M,IBL))
          ENDIF
        ENDIF
      ENDDO
!           IF(LNEGHYP.AND..NOT.LL2D) THEN
!             CALL COPPZ(ISTROW,IENDROW,ZQT5,ZTT5,QT5,TT5)
!             CALL QNEGHYPAD(ISTROW,IENDROW,QT0,TT0,SPT0
!    S                       ,QT5,TT5,SPT5)
!           ENDIF
    ENDIF
  ENDIF
ENDIF

IF (LSLAG.AND.LMESSP) THEN
  IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
  IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
ENDIF

!    -------------------------------------------------------------------
!*       3.   FOURIER SPACE COMPUTATIONS :
!             INVERSE FOURIER TRANSFORM, READ IN FOURIER DATA.
!             ------------------------------------------------

CALL GSTATS(35,1)
IF(CDCONF(3:3) /= '0')THEN
  IF(IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
    IF(LMESSP.OR.NSLBCT(3,IMLAT) == 1) THEN
      IF (LIDMODEL .AND. CDCONF(6:6) == 'V') THEN
         IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5
         ZGT0(:,1:IGPTRAJFLDS,:) = GPDEPART(:,1:IGPTRAJFLDS,:)
       ENDIF
      CALL FTINVHAD(CDCONF(3:3),LLDERR,ISTROW,&
       &IENDROW,KBLOCKS,ZWORK,KWORK,ZGT0)
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       9.    LOOP CONTROL
!              ------------

IF(.NOT.LMESSP.AND.IMLAT < NSLBR) GO TO 121

!    -------------------------------------------------------------------
!*       8.    DESALLOCATIONS
!              --------------

IF (ALLOCATED(ZGTC)) DEALLOCATE(ZGTC)

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE SCAN2MAD
