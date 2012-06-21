SUBROUTINE SUSC2B

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NSLSTA   ,NSLONL   ,NSLOFF   ,NSLEXT   ,&
            &NSLCORE  ,NASLB1   ,NSLMPBUFSZ,NSLPROCS,NSLRPT   ,&
            &NSLSPT   ,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR ,&
            &NOBSTA   ,NOBONL    ,NOBOFF ,&
            &NSLCOMM  ,MYSETW  ,NPTRLS ,NFRSTLOFF 
USE YOMDIM   , ONLY :  NDGLL    ,NPROMA   ,NDGLG    ,NDGSAL   ,NFLEVG   ,&
            &NDGSUR   ,NFPASS   ,NDGENL   ,NDLON    ,NDGENG   ,&
            &NDGSAG   ,NGPBLKS  ,NDGSAH   ,&
            &NDGENH   ,NFPAUXB  ,NG2D9    ,NG3D9    ,NG3DH9   ,&
            &NXMAX    ,NSMAX    ,NCPEC    ,NCPEC2   ,&
            &LGPUA    ,NFGPUA   ,LSPO3    ,LGPO3    ,NLED2
USE YOMCST   , ONLY : RPI      ,RA
USE YOMDPHY  , ONLY : NGP      ,NCSS     ,NVCLIX   ,NTILES
USE YOMCT0   , ONLY : NCONF    ,LALLOPR   ,NPRINTLEV  ,&
             &LSLAG    ,LTWOTL   ,LELAM   ,&
             &LOBSC1  ,LOBS     ,NPROC    ,LOUTPUT  ,&
             &NSTOP    ,LNHDYN
USE YOMCT0B  , ONLY : LECMWF
USE YOMGEM   , ONLY : NLOEN    ,RSTRET   ,NGPTOT   ,NGPTOTG  ,&
             &NMEN    ,NLOENG   ,NMENG    ,NMENTC
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMLEG   , ONLY : RLATIG   ,RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMDYN   , ONLY : TSTEP    ,VMAX1    ,VMAX2    ,NSITER   ,&
             &LADVF    ,L2TLFF
USE YOMIOS   , ONLY : NPCKFGU  ,NPCKFGP  ,NPCKFGX  ,NPCKFCF  ,&
            &NPCKFXF  ,NPCKFGP5 ,NPCKFT9
USE YOMNMIA  , ONLY : NVMODM   ,&
            &LRPIMP   ,LNOINI
USE YOMSC2   , ONLY : &
            &NSLWIDE  ,NSLB1    ,NFLDSLB1 ,NSLB2    ,NFLDSLB2  ,&
            &NOBB1    ,NFLDOBB1 ,&
            &NLENSLB1 ,NLENSLB2 ,NLENOBB1  ,&
            &NDIEND   ,NDIST    ,&
            &NCIEND   ,NCIST    ,NOBWIDE
USE YOMSLREP , ONLY : LSLADREP
USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
USE YOMXFU   , ONLY : NFDXFU   ,LXFU
USE YOMGT9B  , ONLY : GT9BUF
USE YOMGPPB  , ONLY : GPPBUF
USE YOMGFUB  , ONLY : GFUBUF
USE YOMXFUB  , ONLY : XFUBUF
USE YOMSPHB  , ONLY : NLENSPHB ,SPHBUF   ,NSTASPHB
USE YOMHOUB  , ONLY : NLENHOUB ,HOUBUF   ,NSTAHOUB
USE YOMPINB  , ONLY : RPINBUF  ,NSTAPINB
USE YOMVX    , ONLY : NVXTSK   ,VMAX     ,VMOXM   ,VCFL
USE YOMPHY   , ONLY : LSOLV
USE YOMGPUAB , ONLY : GPUABUF
USE YOMANEB  , ONLY : ANEBUF    ,NANEBU   ,NANEBV   ,NANEBZ   ,&
            &NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBO3  ,NANEBSP  ,&
            &NANEBRAD ,NANEBTCW ,NANEVARS ,&
            &NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANEBTO3 ,&
            &NANERADS ,NANERADL
USE YOMVAR   , ONLY : NBGVECS  ,NOANEF   ,LAVCGL   ,LBGOBS
USE YOMTPHY  , ONLY : NLENGT95B,NLENGTT5B,NLENGTS5B,&
            &TRAJPHYS ,&
            &TRAJPHTE,TRAJPHSF
USE YOMTRSL  , ONLY : NLENGTSLB,TRAJSL   ,NTRSLTYPE ,&
            &NPCKSLTRAJ
USE YOMTNH   , ONLY : NLENNH95B,TRAJNH
USE YOMTIT   , ONLY : NLENIT15B,TRAJIT
USE YOPHNC   , ONLY : LETRAJPT
USE YOMIOP   , ONLY : NPCKFT95 ,NPCKFTS5 ,&
            &NG3D95   ,NG3P95  ,NG3DT95  ,NG3PR95  ,&
            &NG3S95   ,NG2D95  ,NG2T95   ,NG2DS5   ,NG2DSF5
USE YOMIOPNH , ONLY : NG3NH95  ,LTRAJNH
USE YOMSIMPHL, ONLY : LTRAJPS  ,LTRAJPST
USE YOMRCOEF , ONLY : LRCOEF    ,NG3SR   ,&
            &NPCKFSR  ,NLENGSRB ,SOLRAD    ,NLENGTRB ,LGLOBRAD ,&
            &THERRAD  ,TRWEIGHT ,TRMATSUM 
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer ,&
                             & ALLOCATE_GRIDPOINT_BUFFER
USE YOMMASK  , ONLY : LSLONDEM, MASK_SL1

#ifdef DOC

!**** *SUSC2B*  Initialize control of scan2 (calc in gridpoint space)

!     Purpose.
!     -------
!           Initialize YOMSC2, the common that controls the
!           multi - tasking and buffer usage in the grid - point
!           calculations under SCAN2MSM/DM.
!           Also prepare memory buffers.

!     Interface.
!     ---------
!        *CALL*  *SUSC2B*

!        Explicit arguments : None
!        ------------------
!        Implicit arguments :
!        ------------------
!        see above "USE MODULE"

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Several multitasking routines (LOCK... and EV... routines).
!        TRMTOL (transpositions for distributed memory).
!        MIOOPEN (IO scheme).
!        SUSIZBUF,SUSLB,SUSLB2,SLCSET


!     Author.
!     ------
!        Mats Hamrud  * ECMWF *

!     Modifications.
!     -------------
!        Original  : 91-01-15
!        D. Giard  : 92-05-13 correction of NWFADT (acc. of diab. tend.)
!        JM.Piriou : 92-05-13 initialize NDHTSK (horiz. diag. DDH)
!        D. Giard  : 92-05-22 semi-lag. buffers added for NNMI
!        D. Giard  : 92-05-25 accumulation of diabatic tendencies for ps
!        D. Dent   : 92-06-25 NSLB1 buffer size for LSLAG
!        M.H./D.G. : 92-08-04 I/O for diabatic tendencies corrected
!        D. Giard  : 92-11-09 I/O for accumulation of diabatic tendencies
!        J.N. T    : 92-11-26 introduction of a new buffer for observations
!        K. Yessad : 92-12-18 Non interpolating vertical scheme.
!        F.Bouttier: 92-11-27 SL1 buffers for E.K.F., too
!        L.Labbe   : 93-04-15 new configuration 821
!        R.ElKhatib: 93-05-10 Spectral "brake"
!        M.Hamrud  : 93-06-01 Supress some fields from non-interpolating
!                               vertical scheme
!        M.Hamrud  : 93-11-18 Supress Fourier 2 buffer
!        K.Yessad  : 93-12-14 Interpolations at medium point
!                               semi-lagrangian temperature equation
!        C.Temperton:93-12-20 interpolation at mid-point for
!                               semi-Lagrangian moisture equation
!        C.Temperton:94-01-12 compute revised values of VMAX1, VMAX2
!        KY & REK  : 94-02-18 Harmonisation of enhanced diffusions (LFREIN)
!        R.ElKhatib: 94-03-03 Full-POS inplementation
!        M.Hortal  : 94-03-23 interpolation at mid-point for
!                               semi-Lagrangian momentum equations
!        J.N.Thepaut:94-08-23 logic for incremental
!        C.Temperton:94-05-17 spectral RT option
!        M.Hamrud  : 94-04-07 upper air gridpoint fields
!        M.Tolstykh: 94-10-17 setup for CUD-5 interpolation
!        K.Yessad  : 95-01    minor corrections for CUD-5
!                               (remove useless quantities NBFLDO and NBFLDM)
!        D. Giard  : 95-06-06 NFLDOBB1 : +4 for new surface analysis (OI)
!        L.Isaksen : 95-06-06 NSTAPINB changed
!        K.Yessad  : 95-10    optimisation of NSLWIDE for 2TL SL scheme
!        R.ElKhatib: 95-11-20 safe-keeping gridpoint fields before
!                               post-processing
!        K. Yessad : 96-04    NSLWIDE computed according to NDGSUR.
!        JP.Piedelievre:97-03 MPP for LCUMFU and LXFU. Length of buffers
!        F.Taillefer:97-05    NFLDOBB1 +2 for DL and DM (wind interpolation)
!        M.Janiskova:95-12-06 Trajectory at t-dt for TL and AD of simplified
!                             physical parametrizations
!        J.F. Mahfouf: 96-09-23 Trajectory at t-dt for TL and AD of physics
!        Modified SEPT 1996 by K. YESSAD:
!          - Spectral transforms for transmission coefficients.
!        Modified FEB 1997 by K. YESSAD:
!          - removal of NFPSUR.
!          - parallelisation of FULL-POS, environment for variables
!            using NFPWIDE.
!        JPh. Piedelievre (March 1997) : MPP for LCUMFU and LXFU. Length of
!          buffers.
!        K. YESSAD (August 1997): cleaning for CY18, bug correction for
!          computation of NSLBCT(5,.) to NSLBCT(8,.) for DM.
!        F.Taillefer:97-10-08 NFLDOBB1 +2*NFLEVG+1 for sigma guess (CANARI)
!        L. Dragulanescu: 97-05-25 801 ALADIN
!        C.Fischer : 97-10-23 Call SUEFPCSET in Aladin case
!        D. Giard  : 97-08    initialization of XFUBUF, GFUBUF
!        F. Veerse 97-11-18 : Allocate NSLSTA,NSLONL,NSLOFF for conf. 131
!        K. YESSAD (JAN 1998): merge of SLCSET and SUFPCSET into
!         SLCSET + some optimisations of Lars Isaksen.
!        C.Temperton: 98-01-19 2TL SL scheme for SWE model.
!        C. Fischer: 98-06-17 remove calls to ESLCSET and SUEFPCSET (Ald)
!        K. YESSAD: 98-08-05. Cleaning.
!         - SUSLB split into SUSLB and SUSLB2.
!         - removal of the 2TLSL options requiring an anterior point.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!        E.Andersson : 98-08-18 TOVS radiance background errors
!        R. El Khatib 98-10-06 LFPOSBUF
!        C.Temperton : 98-12-22 adjoint of 2TL SL scheme for SWE model.
!        C.Temperton : 99-01-21 storage of trajectory for tangent-linear
!           and adjoint of semi-Lagrangian (SWE only so far)
!        R. El Khatib 98-10-06 LFPOSBUF
!        V.Casse     98-11    NFLDOBB1
!        D.Salmond and Bob Carruthers 99-05 NLTSGTB(MYSETA) changed to 
!                                           NLTSGTB(MYSETW)
!        M. Charron  99-02-01 non-hydrostatic trajectories
!        M. Janiskova: 99-02-21 solar and thermal radiation coefficients
!        D.Salmond  99-06  Optimisation of TRMTOL
!        G.Mozdzynski 99-09 call slcset for observation halo 
!        C.Temperton : 99-06-17 TL/AD of 2TL SL scheme for SWE model -
!                      4 more fields stored to allow L2TLFF option
!        R. El Khatib 99-08-13 Move NFPWIDE-related computations to SUFPWIDE
!        D.Salmond  99-08  Removal of NSLBCT for LMESSP=.TRUE.
!        J. Jerman & R. El Khatib 99-11-10 SUSC2 => SUSC2A + SUSC2B
!        C.Temperton : 99-08-24 storage of trajectory for tangent-linear
!           and adjoint of semi-Lagrangian (3D model)
!        C.Temperton : 00-02-14 LSLAG and NCONF=601
!        P.Viterbo  99-09  Surface tiles for observations
!        M.Janiskova 2000-01 Trajectory for AD phys.tendencies
!        Y.Tremolet  00-08-07 Remove GP5BUF
!        G.Mozdzynski 2000-07 bit reproducibility support
!        C.Temperton : 00-07-10 Allow NPCKSLTRAJ=2
!        C.Temperton : 00-10-10 LSLAG and NCONF=801
!        C.Temperton : 01-01-25 Bit-reproducibility for NCONF=601,801
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

! * LOCAL INTEGER SCALARS:
INTEGER_M :: J, IU, JL, IDWIDE, &
             &ISTA, IEND, &
             &ISLWM2, ISLRPTSUR, ISLSPTSUR, JGL, &
             &JGLLOC, &
             &IGLGLO, ILBRLATI, IUBRLATI, ISUMMEN, &
             &ILEN, IFLDSGT9, IS, IFLDSGTT5, &
             &IFLDSGT95, IFLDSGTS5, IFLDSGSR, INUMLEV, IFLDSNH95, &
             &IFLDSIT15, IFLDSGTSL, &
             &IBITS, JK, JM, IORDR, IREC, ILENPINB, &
             &IOBMAPLEN, ISLMAPLEN, IADMAPLEN

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LL2D, LLINTERPSL, LLP

! * LOCAL REAL SCALARS:
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZD5, ZD6, ZDL, ZISLWM2, ZLTRAJ, ZRAPVMAX

! * LOCAL INTEGER ALLOCATABLE ARRAYS:
INTEGER_M, ALLOCATABLE :: ISLSENDPOS(:)
INTEGER_M, ALLOCATABLE :: ISLRECVPOS(:)
INTEGER_M, ALLOCATABLE :: ISENDPTR(:)
INTEGER_M, ALLOCATABLE :: IRECVPTR(:)
INTEGER_M, ALLOCATABLE :: ISLCOMM(:)
INTEGER_M, ALLOCATABLE :: IOBMAP(:,:)
INTEGER_M, ALLOCATABLE :: ISLMAP(:,:)
INTEGER_M, ALLOCATABLE :: IADMAP(:,:)


!    -------------------------------------------------------------------
!*        2. INITIALIZE YOMSC2.
!            -----------------

!*        2.1   CONTROL FOR SCAN2, START ADRESSES FOR ROWS IN BUFFERS ETC.

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

IDWIDE=NDGLG/2 
ISTA=1
IEND=NDGLL


!*        2.2   INTERPOLATION BUFFERS SETUP, NUMBER OF BUFFERS ETC.

!         2.2.1 Computation of NSLWIDE, NSLB1, NSLB2, NOBB1, NFLDOBB1.

IF (NCONF/100 == 2.OR. NCONF/10 == 42.OR. NCONF/10  == 52) THEN
  LL2D = .TRUE.
ELSE
  LL2D = .FALSE.
ENDIF

IF ( NCONF/100  ==  7 ) THEN

! * configurations between 700 and 799.

  NSLWIDE = 3
  NSLB1 = 0
  NFLDSLB1 = 0
  NSLB2 = 0
  NFLDSLB2 = 0
  NOBB1=1
  NFLDOBB1 = 8*NFLEVG + 14
  NFLDOBB1 = NFLDOBB1 + 2 + NVCLIX
  NFLDOBB1 = NFLDOBB1 + 2*NFLEVG + 5
  IF (LSOLV) NFLDOBB1 = NFLDOBB1 + 4

ELSE

! * configurations between 1 and 699 or between 801 and 999.

  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZLTRAJ=1._JPRB
    ELSE
      ZLTRAJ=2._JPRB
    ENDIF
    IF (LELAM) THEN
      ISLWM2=INT(ZLTRAJ*VMAX2*TSTEP*RSTRET/MIN(EDELX,EDELY))
      NSLWIDE = ISLWM2 + 2
    ELSE
      ZDL=ZLTRAJ*VMAX2*TSTEP*RSTRET/RA
      IF (ZDL > (_HALF_*RPI)) THEN
        WRITE(NULOUT,*)'VMAX2 OR TSTEP TOO BIG, TAKE LOWER VALUES.'
        CALL ABOR1('SUSC2B : ABOR1 CALLED')
      ENDIF
      ZISLWM2 = ZDL * (REAL(NDGLG,JPRB) + _HALF_)/RPI
      ISLWM2 = ZISLWM2
      NSLWIDE = ISLWM2 + NDGSUR
!     ----------------------------------------------------------
!     recompute VMAX1, VMAX2 to take full advantage of NSLWIDE:
      ZRAPVMAX=VMAX1/VMAX2
      ZDL = REAL(ISLWM2 + 1,JPRB) * RPI/(REAL(NDGLG,JPRB) + _HALF_)
      IF (TSTEP /= _ZERO_) THEN
        VMAX2 = ZDL * RA/(ZLTRAJ * TSTEP * RSTRET)
        VMAX1 = ZRAPVMAX * VMAX2
        WRITE(NULOUT,'('' REVISED VALUES:'',&
         &'' VMAX1  = '',F6.2,'' VMAX2  = '',F6.2)') VMAX1,VMAX2
      ENDIF
!     ----------------------------------------------------------
    ENDIF
    NSLB1=1
    NSLB2=1

    IF (LOBSC1.OR. NCONF/100 == 1) THEN
      NOBB1=1
      NFLDOBB1 = 8 * NFLEVG + 21
      IF (LSOLV) NFLDOBB1 = NFLDOBB1 + 4
      IF (LECMWF) NFLDOBB1 = NFLDOBB1 + 4
    ENDIF

  ELSE

    IF (LOBSC1.OR. NCONF/100 == 1) THEN
      NSLWIDE = 3
      NOBB1=1
      IF (LOBSC1) THEN
        NFLDOBB1 = (10 + NFPASS) * (NFLEVG + 2) + 4
      ELSEIF (NCONF/100 == 1) THEN
        NFLDOBB1 = 8*NFLEVG + 22
      ENDIF
      IF (LSOLV) NFLDOBB1 = NFLDOBB1 + 4
      IF (LECMWF) NFLDOBB1 = NFLDOBB1 + 4
    ELSE
      NSLWIDE = 0
      NOBB1 = 0
      NFLDOBB1 = 0
    ENDIF
    NSLB1 = 0
    NSLB2 = 1

  ENDIF

  IF (LL2D) THEN
    CALL SUSLB2
  ELSE
    CALL SUSLB
  ENDIF

ENDIF

IF( NSLWIDE > IDWIDE )THEN
  WRITE(NULOUT,'('' SUSC2B : NSLWIDE > IDWIDE, '',2I6)')NSLWIDE,IDWIDE
  CALL ABOR1(' SUSC2B : NSLWIDE > IDWIDE')
ENDIF

!         2.2.2 Allocate arrays based on NSLWIDE or NOBWIDE and initialised 
!               in SLCSET, call SLCSET.Arrays NSLSENDPOS, NSLRECVPOS, NSENDPTR, 
!               NRECVPTR, and NSLCOMM are useless and not initialised if NPROC=1

IF (LSLAG.OR.LOBS.OR.NCONF/100 == 7) THEN  ! WHAT ABOUT LOBSC1 ???
!     ideally nobwide should be computed as a function of nobshor
!     assume nobshor=203 (12 points interp) as this requires the larger halo
  NOBWIDE=2
  NSLWIDE=MAX(NOBWIDE+2,NSLWIDE)
  ALLOCATE(NSLSTA(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
  IF (LLP) WRITE(IU,9) 'NSLSTA   ',SIZE(NSLSTA),SHAPE(NSLSTA)
  ALLOCATE(NSLONL(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
  IF (LLP) WRITE(IU,9) 'NSLONL   ',SIZE(NSLONL),SHAPE(NSLONL)
  ALLOCATE(NSLOFF(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
  IF (LLP) WRITE(IU,9) 'NSLOFF   ',SIZE(NSLOFF),SHAPE(NSLOFF)
  !   * now allocate arrays for observation halo
  ALLOCATE(NOBSTA(NDGSAL-NOBWIDE:NDGENL+NOBWIDE))
  IF (LLP) WRITE(IU,9) 'NOBSTA ',SIZE(NOBSTA),SHAPE(NOBSTA)
  ALLOCATE(NOBONL(NDGSAL-NOBWIDE:NDGENL+NOBWIDE))
  IF (LLP) WRITE(IU,9) 'NOBONL ',SIZE(NOBONL),SHAPE(NOBONL)
  ALLOCATE(NOBOFF(NDGSAL-NOBWIDE:NDGENL+NOBWIDE))
  IF (LLP) WRITE(IU,9) 'NOBOFF ',SIZE(NOBOFF),SHAPE(NOBOFF)

  ALLOCATE(NSLEXT(1-NDLON:NDLON+NDLON,1-NSLWIDE:NDGENL+NSLWIDE))
  IF(LLP)WRITE(IU,9) 'NSLEXT   ',SIZE(NSLEXT   ),SHAPE(NSLEXT )
  ALLOCATE(NSLCORE(NGPTOT)) 
  IF(LLP)WRITE(IU,9) 'NSLCORE  ',SIZE(NSLCORE  ),SHAPE(NSLCORE)
  IF (NPROC > 1) THEN
    ISLRPTSUR=NGPTOTG
    ISLSPTSUR=2*NGPTOTG
  ELSE
    ISLRPTSUR=0
    ISLSPTSUR=0
  ENDIF
  ALLOCATE(ISLSENDPOS(ISLSPTSUR))
  ALLOCATE(ISLRECVPOS(ISLRPTSUR))
  ALLOCATE(ISENDPTR(NPROC+1))
  ALLOCATE(IRECVPTR(NPROC+1))
  ALLOCATE(ISLCOMM(NPROC))
  ALLOCATE(IOBMAP(4,NDGLG))
  ALLOCATE(IADMAP(4,NDGLG))
  ALLOCATE(ISLMAP(4,NDGLG))

!  * slcset is called to compute a halo based on a standard or double halo width
!     note that only nobsta,nobonl,noboff are updated here
  CALL SLCSET('OB',NOBWIDE,ISLRPTSUR,ISLSPTSUR,&
   &NOBSTA,NOBONL,NOBOFF,NSLEXT,NSLCORE,NASLB1,&
   &NSLPROCS,NSLMPBUFSZ,NSLRPT,NSLSPT,&
   &ISLSENDPOS,ISLRECVPOS,ISENDPTR,IRECVPTR,ISLCOMM,IOBMAP,IOBMAPLEN)

!   * call of slcset for a halo based on a standard halo width
  CALL SLCSET('SL',NSLWIDE,ISLRPTSUR,ISLSPTSUR,&
   &NSLSTA,NSLONL,NSLOFF,NSLEXT,NSLCORE,NASLB1,&
   &NSLPROCS,NSLMPBUFSZ,NSLRPT,NSLSPT,&
   &ISLSENDPOS,ISLRECVPOS,ISENDPTR,IRECVPTR,ISLCOMM,ISLMAP,ISLMAPLEN)

  IF(.NOT.LSLADREP.AND.LSLONDEM)THEN

    IF(.NOT.ALLOCATED(MASK_SL1))THEN
      ALLOCATE(MASK_SL1(NASLB1+4))
    ELSE
      DEALLOCATE(MASK_SL1)
      ALLOCATE(MASK_SL1(NASLB1+4))
    ENDIF

    MASK_SL1=0

  ENDIF

  IF (LSLADREP.AND.LSLAG.AND.(NCONF == 131.OR.NCONF == 401&
   &.OR.NCONF == 601.OR.NCONF == 801)) THEN
!       * call of slcset for a halo based on a double standard halo width
    NSLWIDE=NSLWIDE*2
    IF(ALLOCATED(NSLEXT)) DEALLOCATE(NSLEXT)
    IF(ALLOCATED(NSLCORE)) DEALLOCATE(NSLCORE)
    ALLOCATE(NSLEXT(1-NDLON:NDLON+NDLON,1-NSLWIDE:NDGENL+NSLWIDE))
    IF(LLP)WRITE(IU,9) 'NSLEXT   ',SIZE(NSLEXT   ),SHAPE(NSLEXT )
    ALLOCATE(NSLCORE(NGPTOT)) 
    IF(LLP)WRITE(IU,9) 'NSLCORE  ',SIZE(NSLCORE  ),SHAPE(NSLCORE)
    IF (NPROC > 1) THEN
      ISLRPTSUR=2*NASLB1
      ISLSPTSUR=4*NASLB1
    ELSE
      ISLRPTSUR=0
      ISLSPTSUR=0
    ENDIF
    IF(ALLOCATED(ISLSENDPOS)) DEALLOCATE(ISLSENDPOS)
    IF(ALLOCATED(ISLRECVPOS)) DEALLOCATE(ISLRECVPOS)
    ALLOCATE(ISLSENDPOS(ISLSPTSUR))
    ALLOCATE(ISLRECVPOS(ISLRPTSUR))
    IF(ALLOCATED(NSLEXT)) DEALLOCATE(NSLEXT)
    IF(ALLOCATED(NSLSTA)) DEALLOCATE(NSLSTA)
    IF(ALLOCATED(NSLONL)) DEALLOCATE(NSLONL)
    IF(ALLOCATED(NSLOFF)) DEALLOCATE(NSLOFF)
    ALLOCATE(NSLEXT(1-NDLON:NDLON+NDLON,1-NSLWIDE:NDGENL+NSLWIDE))
    IF(LLP)WRITE(IU,9) 'NSLEXT   ',SIZE(NSLEXT   ),SHAPE(NSLEXT )
    ALLOCATE(NSLSTA(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
    IF (LLP) WRITE(IU,9) 'NSLSTA   ',SIZE(NSLSTA),SHAPE(NSLSTA)
    ALLOCATE(NSLONL(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
    IF (LLP) WRITE(IU,9) 'NSLONL   ',SIZE(NSLONL),SHAPE(NSLONL)
    ALLOCATE(NSLOFF(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
    IF (LLP) WRITE(IU,9) 'NSLOFF   ',SIZE(NSLOFF),SHAPE(NSLOFF)

    CALL SLCSET('AD',NSLWIDE,ISLRPTSUR,ISLSPTSUR,&
     &NSLSTA,NSLONL,NSLOFF,NSLEXT,NSLCORE,NASLB1,&
     &NSLPROCS,NSLMPBUFSZ,NSLRPT,NSLSPT,&
     &ISLSENDPOS,ISLRECVPOS,ISENDPTR,IRECVPTR,ISLCOMM,IADMAP,IADMAPLEN)


    CALL SUSLAD1(IADMAPLEN,ISLMAPLEN,IADMAP,ISLMAP)

  ENDIF

  IF (NPROC > 1) THEN
    ALLOCATE(NSLSENDPOS(NSLSPT))
    IF (LLP) WRITE(IU,9) 'NSLSENDPOS',SIZE(NSLSENDPOS),SHAPE(NSLSENDPOS)
    ALLOCATE(NSLRECVPOS(NSLRPT))
    IF (LLP) WRITE(IU,9) 'NSLRECVPOS',SIZE(NSLRECVPOS),SHAPE(NSLRECVPOS)
    ALLOCATE(NSENDPTR(NSLPROCS+1))
    IF (LLP) WRITE(IU,9) 'NSENDPTR  ',SIZE(NSENDPTR  ),SHAPE(NSENDPTR  )
    ALLOCATE(NRECVPTR(NSLPROCS+1))
    IF (LLP) WRITE(IU,9) 'NRECVPTR  ',SIZE(NRECVPTR  ),SHAPE(NRECVPTR  )
    ALLOCATE(NSLCOMM(NSLPROCS))
    IF (LLP) WRITE(IU,9) 'NSLCOMM   ',SIZE(NSLCOMM   ),SHAPE(NSLCOMM   )
    NSLSENDPOS(1:NSLSPT)=ISLSENDPOS(1:NSLSPT)
    NSLRECVPOS(1:NSLRPT)=ISLRECVPOS(1:NSLRPT)
    NSENDPTR(1:NSLPROCS+1)=ISENDPTR(1:NSLPROCS+1)
    NRECVPTR(1:NSLPROCS+1)=IRECVPTR(1:NSLPROCS+1)
    NSLCOMM(1:NSLPROCS)=ISLCOMM(1:NSLPROCS)
  ENDIF

  IF(ALLOCATED(ISLSENDPOS)) DEALLOCATE(ISLSENDPOS)
  IF(ALLOCATED(ISLRECVPOS)) DEALLOCATE(ISLRECVPOS)
  IF(ALLOCATED(ISENDPTR)) DEALLOCATE(ISENDPTR)
  IF(ALLOCATED(IRECVPTR)) DEALLOCATE(IRECVPTR)
  IF(ALLOCATED(ISLCOMM)) DEALLOCATE(ISLCOMM)

  IF (LSLADREP.AND.LSLAG.AND.(NCONF == 131.OR.NCONF == 401&
   &.OR.NCONF == 601.OR.NCONF == 801)) THEN
!     Initialise constant arrays for SL adjoint interpolations
    CALL SUSLAD2
  ENDIF

ENDIF

! ** arrays used only in semi-Lagrangian and observation
!    interpolations: currently NSLWIDE is kept for dimension.
DEALLOCATE(NLOEN)
DEALLOCATE(NMEN)
ALLOCATE(NLOEN  (NDGSAL-NSLWIDE:NDGLL+NSLWIDE))
IF(LLP)WRITE(IU,9) 'NLOEN    ',SIZE(NLOEN    ),SHAPE(NLOEN    )
ALLOCATE(NMEN   (NDGSAL-NSLWIDE:NDGLL+NSLWIDE))
IF(LLP)WRITE(IU,9) 'NMEN     ',SIZE(NMEN     ),SHAPE(NMEN     )

DO JGLLOC=NDGSAL-NSLWIDE,NDGLL+NSLWIDE
  IGLGLO=NPTRLS(MYSETW)+JGLLOC-1
  IF( IGLGLO >= NDGSAG.AND.IGLGLO <= NDGENG )THEN
    NLOEN(JGLLOC)=NLOENG(IGLGLO)
    NMEN (JGLLOC)=NMENG(IGLGLO)
  ENDIF
ENDDO


LLINTERPSL=.FALSE.
IF (LELAM) THEN
  IF (LSLAG) LLINTERPSL=.TRUE.
!???    IF (switch for observation interpolation ???) LLINTERPSL=.TRUE.
ELSE
  IF(NDGSAG <= 0.AND.NDGENG >= NDGLG+1) LLINTERPSL=.TRUE.
ENDIF

IF(LLINTERPSL)THEN
! ** arrays used only in semi-Lagrangian and observation
!    interpolations: currently NSLWIDE is kept for dimension.
  ILBRLATI = MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF
  IUBRLATI = MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
  ALLOCATE(RIPI0(ILBRLATI:IUBRLATI))
  IF (LLP) WRITE(IU,9) 'RIPI0    ',SIZE(RIPI0),SHAPE(RIPI0)
  ALLOCATE(RIPI1(ILBRLATI:IUBRLATI))
  IF (LLP) WRITE(IU,9) 'RIPI1    ',SIZE(RIPI1),SHAPE(RIPI1)
  ALLOCATE(RIPI2(ILBRLATI:IUBRLATI))
  IF (LLP) WRITE(IU,9) 'RIPI2    ',SIZE(RIPI2),SHAPE(RIPI2)
  ALLOCATE(RLATI (ILBRLATI:IUBRLATI))
  IF (LLP) WRITE(IU,9) 'RLATI    ',SIZE(RLATI),SHAPE(RLATI)
  DO JGL= ILBRLATI,IUBRLATI
    IGLGLO=JGL+NFRSTLOFF
    IF(LELAM) THEN
      RIPI0(JGL)=-_ONE_
      RIPI1(JGL)= _ONE_
      RIPI2(JGL)=-_ONE_
    ELSE
      IF(IGLGLO >= 0.AND.IGLGLO <= NDGLG) THEN
        ZD1=RLATIG(IGLGLO-1)-RLATIG(IGLGLO)
        ZD2=RLATIG(IGLGLO-1)-RLATIG(IGLGLO+1)
        ZD3=RLATIG(IGLGLO-1)-RLATIG(IGLGLO+2)
        ZD4=RLATIG(IGLGLO  )-RLATIG(IGLGLO+1)
        ZD5=RLATIG(IGLGLO  )-RLATIG(IGLGLO+2)
        ZD6=RLATIG(IGLGLO+1)-RLATIG(IGLGLO+2)

        RIPI0(JGL)=-_ONE_/(ZD1*ZD4*ZD5)
        RIPI1(JGL)= _ONE_/(ZD2*ZD4*ZD6)
        RIPI2(JGL)=-_ONE_/(ZD3*ZD5*ZD6)
      ENDIF
    ENDIF
    RLATI(JGL)=RLATIG(IGLGLO)
  ENDDO
ENDIF

!         2.2.4 compute NLENSLB1, NLENSLB2, NLENOBB1,
!               (remark: NLENSLB1 and NLENSLB2 are currently useless)

NLENSLB1 = NASLB1 * NFLDSLB1
NLENSLB2 = NGPBLKS*NPROMA * NFLDSLB2
NLENOBB1 = NGPBLKS*NPROMA * NFLDOBB1

!         2.2.5 compute NDGSAH, NDGENH for SL or observation interpolations.

NDGSAH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF
NDGENH = MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF


!*        2.3   PRINTS ON OUTPUT

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' COMMON YOMSC2'')')
  IF (NPRINTLEV >= 1) THEN
    WRITE(NULOUT,'('' NDIST  ,NDIEND '')')
    WRITE(NULOUT,'(16(1X,I6))')(NDIST(JGL),NDIEND(JGL),JGL=ISTA,IEND)
    WRITE(NULOUT,'('' NCIST  ,NCIEND '')')
    WRITE(NULOUT,'(16(1X,I6))')(NCIST(JGL),NCIEND(JGL),JGL=ISTA,IEND)
  ENDIF
  WRITE(NULOUT,'(''NSLWIDE ='',I4,'' NSLB1 ='',I4,'' NSLB2 ='',I4 &
   &,'' NOBB1 ='',I4,'' NFLDSLB1 ='',I4,'' NFLDSLB2 ='',I4 &
   &,'' NFLDOBB1 ='',I4,/,'' NLENSLB1 ='',I9,'' NLENSLB2 ='',I9 &
   &,'' NLENOBB1 ='',I9,'' NGPTOT ='',I8)') NSLWIDE,NSLB1,NSLB2 &
   &,NOBB1,NFLDSLB1,NFLDSLB2 &
   &,NFLDOBB1,NLENSLB1,NLENSLB2 &
   &,NLENOBB1,NGPTOT
  WRITE(NULOUT,'(1X,A,I4,A,I4)')' NDGSAH = ',NDGSAH,' NDGENH = ',NDGENH
ENDIF


!*        3.3   TIMESTEP T - DT

!*        3.3.1   TIMESTEP T - DT FOR GRIDPOINT

IF (NG3D9 /= 0.OR.NG3DH9 /= 0.OR.NG2D9 /= 0) THEN
  IFLDSGT9 = NG3D9 * NFLEVG + NG3DH9 * (NFLEVG+1) + NG2D9
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GT9BUF',GT9BUF,IFLDSGT9,NPCKFT9)
ENDIF

!*        3.3.2   TIMESTEP T-DT FOR TRAJECTORY
!                 (PHYSICS OR SIMPLIFIED PHYSICS )

IF(LTRAJPS)THEN
  IFLDSGT95 = NG3D95*NFLEVG+NG3P95*(NFLEVG+1)+NG3S95*NCSS+&
             &NG2T95*NTILES+NG2D95
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFT95-1)/NPCKFT95
  ENDDO
  NLENGT95B = ILEN    * IFLDSGT95
  ALLOCATE(TRAJPHYS(NLENGT95B,0:NSTOP))
  IF (LLP) WRITE(IU,9) 'TRAJPHYS ',SIZE(TRAJPHYS),SHAPE(TRAJPHYS)
ENDIF

IF(LETRAJPT .OR. LTRAJPST)THEN
  IFLDSGTT5 = NG3DT95*NFLEVG+NG3PR95*(NFLEVG+1)+NG2DSF5
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFT95-1)/NPCKFT95
  ENDDO
  NLENGTT5B = ILEN    * IFLDSGTT5
  ALLOCATE(TRAJPHTE(NLENGTT5B,0:NSTOP))
  IF (LLP) WRITE(IU,9) 'TRAJPHTE ',SIZE(TRAJPHTE),SHAPE(TRAJPHTE)
ENDIF

IF (LTRAJPS) THEN
  IFLDSGTS5 = NG2DS5
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFTS5-1)/NPCKFTS5
  ENDDO
  NLENGTS5B = ILEN    * IFLDSGTS5
  ALLOCATE(TRAJPHSF(NLENGTS5B,0:NSTOP+1))
  IF (LLP) WRITE(IU,9) 'TRAJPHSF ',SIZE(TRAJPHSF),SHAPE(TRAJPHSF)
ENDIF

!*        3.3.3 RADIATION COEFFICIENTS

!         Solar radiation coefficients and correction for
!         thermal radiation

IF (LRCOEF) THEN

  IFLDSGSR = NG3SR*NFLEVG
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFSR-1)/NPCKFSR
  ENDDO
  NLENGSRB = ILEN    * IFLDSGSR

  ALLOCATE(SOLRAD(NLENGSRB))
  IF (LLP) WRITE(IU,9) 'SOLRAD ',SIZE(SOLRAD),SHAPE(SOLRAD)

!          Matrix of thermal radiation coefficients
!          (warning: it is supposed that npckfthr has to be 1 !!!)

  NLENGTRB = NGPBLKS

  INUMLEV=(NFLEVG+1)*(NFLEVG+1)

  IF (LGLOBRAD) THEN
    ALLOCATE(THERRAD(1,INUMLEV))
    THERRAD(:,:)=_ZERO_
    IF (LLP) WRITE(IU,9) 'THERRAD ',SIZE(THERRAD),SHAPE(THERRAD)

    ALLOCATE(TRWEIGHT(NFLEVG+1,NFLEVG+1))
    TRWEIGHT(:,:)=_ZERO_
    IF(LLP) WRITE(IU,9) 'TRWEIGHT ',SIZE(TRWEIGHT),SHAPE(TRWEIGHT)

    ALLOCATE(TRMATSUM(NFLEVG+1,NFLEVG+1))
    TRMATSUM(:,:)=_ZERO_
    IF(LLP) WRITE(IU,9) 'TRMATSUM ',SIZE(TRMATSUM),SHAPE(TRMATSUM)
  ELSE
    ALLOCATE(THERRAD(NLENGTRB,INUMLEV))
    THERRAD(:,:)=_ZERO_
    IF (LLP) WRITE(IU,9) 'THERRAD ',SIZE(THERRAD),SHAPE(THERRAD)
  ENDIF

ENDIF

!*        3.3.4   TIMESTEP T-DT FOR TRAJECTORY
!                 (NON-HYDROSTATIC AND ITERATION IN NHS)

IF(LNHDYN.AND.LTRAJNH) THEN
  IFLDSNH95 = NG3NH95*NFLEVG+1
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFT95-1)/NPCKFT95
  ENDDO
  NLENNH95B = ILEN    * IFLDSNH95
  ALLOCATE(TRAJNH(NLENNH95B,0:NSTOP))
  IF(LLP) WRITE(IU,9) 'TRAJNH ',SIZE(TRAJNH),SHAPE(TRAJNH)
ENDIF

IF(LNHDYN.AND.LTRAJNH.AND.(NSITER > 0)) THEN
  IFLDSIT15 = 13*NFLEVG+1
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFT95-1)/NPCKFT95
  ENDDO
  NLENIT15B = ILEN    * IFLDSIT15
  ALLOCATE(TRAJIT(0:NSTOP,NLENIT15B))
  IF(LLP) WRITE(IU,9) 'TRAJIT ',SIZE(TRAJIT),SHAPE(TRAJIT)
ENDIF

!*        3.3.5   TIMESTEP T-DT FOR TRAJECTORY
!              (T/L OR ADJOINT OF SEMI-LAGRANGIAN)

IF (NTRSLTYPE <= 1) THEN
  IF (LL2D) THEN
    IFLDSGTSL = 3
  ELSE
    IFLDSGTSL = 7*NFLEVG
  ENDIF
ELSEIF (NTRSLTYPE == 2) THEN
  IF (LL2D) THEN
    IFLDSGTSL = 14
  ELSE
    IFLDSGTSL = 14*NFLEVG+1
    IF (LADVF.AND.L2TLFF) IFLDSGTSL = IFLDSGTSL+2*NFLEVG
    IF (LGPO3.OR.LSPO3) IFLDSGTSL = IFLDSGTSL+NFLEVG
  ENDIF
ENDIF

IF ((NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.&
 &NCONF == 421.OR.NCONF == 521.OR.NCONF == 601.OR.NCONF == 801)&
 &.AND. LSLAG) THEN

  IF (NTRSLTYPE/=2 .OR. LL2D) THEN ! Not very clean but allows for Clive's
    ILEN=0                         ! trajectory to work in parallel with
    DO JL=1,NGPTOT,NPROMA          ! new traj.
      IS=MIN(NGPTOT-JL+1,NPROMA)
      ILEN=ILEN+(IS+NPCKSLTRAJ-1)/NPCKSLTRAJ
    ENDDO
    NLENGTSLB = ILEN    * IFLDSGTSL
  ELSE
    NLENGTSLB=1
  ENDIF
  ALLOCATE(TRAJSL(NLENGTSLB,0:NSTOP))
  IF (LLP) WRITE(IU,9) 'TRAJSL ',SIZE(TRAJSL),SHAPE(TRAJSL)
ENDIF

!*        3.6   SURFACE WORK ARRAY

IF (NGP /= 0) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GPPBUF',GPPBUF,NGP,NPCKFGP)
ENDIF

!*        3.8   FLUXES WORK ARRAYS

IF (LCUMFU) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GFUBUF',GFUBUF,NFDCFU,NPCKFCF)
ENDIF

IF (LXFU) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('XFUBUF',XFUBUF,NFDXFU,NPCKFXF)
ENDIF

!*        3.9   ENHANCED DIFFUSION WORK ARRAYS

ALLOCATE(VMAX(NFLEVG))
IF (LLP) WRITE(IU,9) 'VMAX     ',SIZE(VMAX),SHAPE(VMAX)
ALLOCATE(VCFL(NFLEVG))
IF(LLP)WRITE(IU,9) 'VCFL     ',SIZE(VCFL     ),SHAPE(VCFL     )
NVXTSK = 0


!    -------------------------------------------------------------------
!*        4. INITIALIZE MEMORY BUFFERS (CONT).
!            --------------------------------

!*        4.1   NMI

IF (.NOT.LNOINI) THEN
  IBITS = NVMODM * (NXMAX + 1)
  DO J = 1,IBITS
    NSTASPHB(J) = -999
    NSTAHOUB(J) = -999
  ENDDO
  ISUMMEN = 0
  DO JK = 1,NVMODM
    DO JM = 0,NXMAX
      IORDR = 3 * (NXMAX + 1 - JM)
      ILEN = IORDR * IORDR
      IREC = (JK - 1) * (NXMAX + 1) + JM + 1
      NSTASPHB(IREC) = ISUMMEN
      NSTAHOUB(IREC) = ISUMMEN
      ISUMMEN = ISUMMEN + ILEN
    ENDDO
  ENDDO
  NLENSPHB = ISUMMEN
  NLENHOUB = ISUMMEN
  ALLOCATE(SPHBUF(NLENSPHB))
  ALLOCATE(HOUBUF(NLENHOUB))
  IF (LLP) WRITE(IU,9) 'SPHBUF   ',SIZE(SPHBUF),SHAPE(SPHBUF)
  IF (LLP) WRITE(IU,9) 'HOUBUF   ',SIZE(HOUBUF),SHAPE(HOUBUF)
ENDIF
IF (.NOT.LNOINI .AND. LRPIMP) THEN
  IBITS = 5 + 2 * NVMODM
  ISUMMEN = 0
  NSTAPINB(1) = ISUMMEN
  ISUMMEN = ISUMMEN + NCPEC
  NSTAPINB(2) = ISUMMEN
  ISUMMEN = ISUMMEN + NCPEC
  DO JK = 3,IBITS
    NSTAPINB(JK) = ISUMMEN
    ISUMMEN = ISUMMEN + NCPEC2
  ENDDO
  ILENPINB = ISUMMEN
  ALLOCATE(RPINBUF(ILENPINB))
  IF (LLP) WRITE(IU,9) 'RPINBUF  ',SIZE(RPINBUF),SHAPE(RPINBUF)
ENDIF

!*        4.2   UPPER AIR GRIDPOINT

IF (LGPUA) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GPUABUF',GPUABUF,NFGPUA,NPCKFGU)
ENDIF

!*        4.3   GRIDPOINT WORKFILE FOR ANALYSIS/FORECAST ERRORS

IF (LAVCGL .OR. NBGVECS > 0) THEN
  NANEBU   = 0
  NANEBV   = NFLEVG
  NANEBZ   = NFLEVG*2
  NANEBQ   = NFLEVG*3
  NANEBT   = NFLEVG*4
  NANEBVO  = NFLEVG*5
  NANEBSP  = NFLEVG*6
  NANEBO3  = -1
  NANEBTO3 = -1
  NANEBRAD = -1
  NANEBTCW = -1
  NANEBRH2 = -1
  NANEBU10 = -1
  NANEBV10 = -1
  NANEBT2  = -1
  NANEVARS = 7

  IF (LSPO3) THEN
    NANEBO3  = NFLEVG*6
    NANEBSP  = NFLEVG*7+1
    NANEVARS = 8
  ENDIF

  IF(LBGOBS) THEN
    NANERADS = 41
    ALLOCATE(NANERADL(NANERADS))
    IF(LLP) WRITE(IU,9) 'NANERADL ',SIZE(NANERADL),SHAPE(NANERADL)
    NANERADL=&
     &(/    1, 2, 3, 4, 5, 6, 7, 8, 9,10,&
     &11,12,13,14,15,&
     &22,23,24,25,26,27,28,29,30,&
     &31,32,33,34,35,36,37,38,39,40,&
     &41,42,43,44,45,46,47            /)
    NANEBRAD = NFLEVG*6
    NANEBTCW = NFLEVG*6+NANERADS
    NANEBRH2 = NFLEVG*6+NANERADS+1
    NANEBU10 = NFLEVG*6+NANERADS+2
    NANEBV10 = NFLEVG*6+NANERADS+3
    NANEBT2  = NFLEVG*6+NANERADS+4
    NANEBSP  = NFLEVG*6+NANERADS+5
    NANEVARS = 13

    IF (LSPO3) THEN
      NANEBO3  = NFLEVG*6
      NANEBTO3 = NFLEVG*7
      NANEBRAD = NFLEVG*7+1
      NANEBTCW = NFLEVG*7+NANERADS+1
      NANEBRH2 = NFLEVG*7+NANERADS+2
      NANEBU10 = NFLEVG*7+NANERADS+3
      NANEBV10 = NFLEVG*7+NANERADS+4
      NANEBT2  = NFLEVG*7+NANERADS+5
      NANEBSP  = NFLEVG*7+NANERADS+6
      NANEVARS = 15
    ENDIF
  ENDIF

  NOANEF   = NANEBSP + 1       !  SP has to be last in list
  NLED2=MAX(NLED2,2*NOANEF)

  CALL ALLOCATE_GRIDPOINT_BUFFER ('ANEBUF',ANEBUF,NOANEF,1)
ENDIF



9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!    ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSC2B
