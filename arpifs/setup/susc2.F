      SUBROUTINE SUSC2

      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYSETW   ,NPHASE   ,NUMPP    ,NPROCM   ,
     &            MYSETA   ,
     &            NPTRMS   ,NALLMS   ,NULTPP   ,NPTRLS   ,NPROCL   ,
     &            MYSENDSETA,MYRECVSETA,
     &            NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,NSLEXT   ,
     &            NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM  ,
     &            NSLPROCS ,NSLMPBUFSZ,NSLRPT ,NSLSPT   ,
     &            NSLCORE  ,NFPCORE  ,
     &            NAFPB1   ,NFPSTA   ,NFPONL   ,NFPOFF   ,NFPEXT   ,
     &            NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,NFPCOMM,
     &            NFPPROCS ,NFPMPBUFSZ,NFPRPT ,NFPSPT   ,
     &            NPTRFRSTLAT,
     &            NFRSTLAT ,NLSTLAT  ,NLSTLATF ,NSTA     ,NONL     ,
     &            NFRSTLOFF
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGLL    ,NDGNH    ,
     &            NDGSUR   ,NDGSA    ,NDGSAG   ,NDGSAL   ,NDGEN    ,
     &            NDGENG   ,NDGENL   ,NDLON    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX    ,NFLEVG   ,NFPASS   ,NDGSAH   ,
     &            NDGENH   ,NDGSAFPH ,NDGENFPH ,NPROMA   ,NPROMAG  ,
     &            NFGPUA   ,NGTC     ,NG2D1    ,NG2D9    ,NG3D0    ,
     &            NG3D1    ,NG3D9    ,NG3D5    ,NFLILT0  ,NFLILT5  ,
     &            NSMAX    ,NCPEC    ,NCPEC2   ,NXMAX    ,NUMP     ,
     &            NGPBLKS  ,LGPUA    ,NFPGT1   ,NFPAUXB  ,NFPGT0B  ,
     &            LSPO3
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMDPHY  , ONLY : NGP      ,NGP5     ,NCSS     ,NVCLIX
      USE YOMCT0   , ONLY : NCONF    ,NTASKS   ,NSTOP    ,NPRGPNS  ,
     &            NPRTRNS  ,NPRTRW   ,NPRGPEW  ,
     &            NPROC    ,NPRINTLEV,LMLTSK   ,LIOFOU1  ,LIOFOU2  ,
     &            LIOTMDT  ,LIODTND  ,LIOFOU15 ,LIOGPP   ,LIOGP5   ,
     &            LIOCFU   ,LIOXFU   ,LIOHOU   ,LIOPIN   ,LIOGPUA  ,
     &            LSLAG    ,LTWOTL   ,LFPOS    ,LIOGAUX  ,
     &            LOBS     ,LOBSC1   ,LELAM    ,LMESSP   ,LOUTPUT  ,
     &            LMPDIAG  ,LALLOPR  ,LRETC    ,LWRTC    ,LNHDYN   ,
     &            LCANARI
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NMENTC   ,NMENG    ,
     &            NDGLU    ,NSTTYP   ,NGPTOT   ,NBDYSZ   ,NGPTOTG  ,
     &            RSTRET   ,NLOENG
      USE YEMGEO   , ONLY : EDELX    ,EDELY
      USE YOMLEG   , ONLY : RLATIG   ,RLATI    ,RIPI0    ,RIPI1    ,
     &            RIPI2
      USE YOMDYN   , ONLY : TSTEP    ,VMAX1    ,VMAX2    ,LFREIN
      USE YOMIOS   , ONLY : LTRACEIO ,NPCKFT9  ,NPCKFGU  ,NPCKFGP  ,
     &            NPCKFGP5 ,NPCKFGX
      USE YOMNMIA  , ONLY : NVMODM   ,NFILTM   ,LNMIRQ   ,LNMIDB   ,
     &            LTIDCEP  ,LRPIMP   ,LNOINI
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,
     &            NCIST    ,NCIEND   ,NSC2EV   ,NSC2EVO  ,NSC2EVH  ,
     &            NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,NLOCKOB1 ,NLOCKOBL ,
     &            NSLWIDE  ,NSLB1    ,NSLB2    ,NOBB1    ,NFLDSLB1 ,
     &            NFLDSLB2 ,NFLDOBB1 ,NLENSLB1 ,NLENSLB2 ,NLENOBB1 ,
     &            NSLBR    ,NSLB1EV  ,NSLB2EV  ,NOBB1EV  ,NWEVSL1  ,
     &            NWEVSL2  ,NWEVOB1  ,NFPB1    ,NFPB2    ,NFPB1EV  ,
     &            NFPB2EV  ,NFPWIDE  ,NWEVFP1  ,NWEVFP2  ,NLOCKFP1 ,
     &            NLOCKFP2 ,NBFLDA
      USE YOMSC2O  , ONLY : NSC2EVOU ,NSC2EVOV ,NSC2EVOT ,NSC2EVOQ ,
     &            NSC2EVOS ,NLOCKOU  ,NLOCKOV  ,NLOCKOT  ,NLOCKOQ  ,
     &            NLOCKOS
      USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
      USE YOMXFU   , ONLY : NFDXFU   ,LXFU
      USE YOMGT0B  , ONLY : NLENGT0B ,NLENGT1B ,NFLDSGT0 ,NFLDSGT1 ,
     &            NLENGT0B1,NLENGT1B1,GT0BUF   ,NSTAGT0B ,NSTAGT1B ,
     &            NLTSGTB  ,NLTSFTB  ,MSTABF   ,NLENGB   ,NPNTGTB0 ,
     &            NPNTGTB1
      USE YOMGT9B  , ONLY : NLENGT9B ,GT9BUF   ,NSTAGT9B
      USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
      USE YOMGTNB  , ONLY : NLENGTNB ,NWFADT   ,NSTAGTNB
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMSPHB  , ONLY : NLENSPHB ,SPHBUF   ,NSTASPHB
      USE YOMHOUB  , ONLY : NLENHOUB ,HOUBUF   ,NSTAHOUB
      USE YOMPINB  , ONLY : RPINBUF  ,NSTAPINB
      USE YOMMDDH  , ONLY : NDHTSK
      USE YOMLDDH  , ONLY : LHDREP
      USE YOMVX    , ONLY : NVXTSK   ,VMAX     ,VMOXM   ,VCFL
      USE YOMPHY   , ONLY : LSOLV
      USE YOMAUXB  , ONLY : NLENAUXB ,NSTAAUXB
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMLAP   , ONLY : MYMS
      USE YOMANEB  , ONLY : NLENANEB ,NANEBU   ,NANEBV   ,NANEBZ   ,
     &            NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBO3  ,NANEBSP  ,
     &            NANEBRAD ,NANEBTCW ,NANEVARS ,ANEBUF   ,NSTAANEB ,
     &            NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANEBTO3 ,
     &            NANERADS ,NANERADL
      USE YOMVAR   , ONLY : CIOANE   ,NBGVECS  ,NOANEF   ,NIOANE   ,
     &            NPCKFANE ,NEXPBANE ,LAVCGL   ,LIOANE   ,LBGOBS
      USE YOMTPHY  , ONLY : NLENGT95B,NLENGTS5B,TRAJPHYS ,NSTAGT95B,
     &            TRAJPHSF ,NSTAGTS5B
      USE YOMTRSL  , ONLY : NLENGTSLB,TRAJSL   ,NSTAGTSLB,NTRSLTYPE
      USE YOMTNH   , ONLY : NLENNH95B,TRAJNH   ,NSTANH95B
      USE YOPHNC   , ONLY : LETRAJP
      USE YOMIOP   , ONLY : LIOTRPH  ,NPCKFT95 ,NPCKFTS5 ,NG3D95   ,
     &            NG3P95   ,NG3S95   ,NG2D95   ,NG2DS5
      USE YOMIOPNH , ONLY : NG3NH95
      USE YOMSIMPHL, ONLY : LTRAJPS  ,LIOTRPS
      USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB
      USE YOMDIMO  , ONLY : NMXTCHU
      USE YOMVRTL  , ONLY : L801TL
      USE YOMFPG   , ONLY : LFPOSBUF
      USE YEMCT0   , ONLY : NECOAD   ,NECOTL

#ifdef DOC

!**** *SUSC2*  Initialize control of scan2 (calc in gridpoint space)

!     Purpose.
!     -------
!           Initialize YOMSC2, the common that controls the
!           multi - tasking and buffer usage in the grid - point
!           calculations under SCAN2MSM/DM.
!           Also prepare memory buffers.

!     Interface.
!     ---------
!        *CALL*  *SUSC2*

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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "trmtol.h"
      END INTERFACE
      REAL ZDUM(1)
      INTEGER, ALLOCATABLE :: ISLBCT (:,:)
      INTEGER, ALLOCATABLE :: ISTABUF(:)
      INTEGER, ALLOCATABLE :: ILATPBF(:)
      INTEGER, ALLOCATABLE :: ISLSENDPOS(:)
      INTEGER, ALLOCATABLE :: ISLRECVPOS(:)
      INTEGER, ALLOCATABLE :: ISENDPTR(:)
      INTEGER, ALLOCATABLE :: IRECVPTR(:)
      INTEGER, ALLOCATABLE :: ISLCOMM(:)
      INTEGER, ALLOCATABLE :: IFPSENDPOS(:)
      INTEGER, ALLOCATABLE :: IFPRECVPOS(:)
      INTEGER, ALLOCATABLE :: IFPSENDPTR(:)
      INTEGER, ALLOCATABLE :: IFPRECVPTR(:)
      INTEGER, ALLOCATABLE :: IFPCOMM(:)

!    -------------------------------------------------------------------
!*     1. ASSIGN LOCKS AND EVENTS.
!         -----------------------

      IF (LMLTSK) THEN
        NSC2EV=0
        NSC2EVO=0
        NSC2EVH=0
        NSLB1EV=0
        NSLB2EV=0
        NOBB1EV=0
        NFPB1EV=0
        NFPB2EV=0
        CALL LOCKASGN(NLOCKSL1)
        CALL LOCKASGN(NLOCKSL2)
        CALL LOCKASGN(NLOCKOB1)
        CALL LOCKASGN(NLOCKOBL)
        CALL LOCKASGN(NLOCKFP1)
        CALL LOCKASGN(NLOCKFP2)
        CALL LOCKASGN(NLOCKOU)
        CALL LOCKASGN(NLOCKOV)
        CALL LOCKASGN(NLOCKOT)
        CALL LOCKASGN(NLOCKOQ)
        CALL LOCKASGN(NLOCKOS)
        DO J = NDGSA,NDGEN
          CALL EVASGN(NSC2EV(J))
          CALL EVASGN(NSC2EVO(J))
          CALL EVASGN(NSC2EVH(J))
        ENDDO
        CALL EVASGN(NSLB1EV)
        CALL EVPOST(NSLB1EV)
        CALL EVASGN(NSLB2EV)
        CALL EVPOST(NSLB2EV)
        CALL EVASGN(NOBB1EV)
        CALL EVPOST(NOBB1EV)
        CALL EVASGN(NFPB1EV)
        CALL EVASGN(NFPB2EV)
        CALL EVPOST(NFPB1EV)
        CALL EVPOST(NFPB2EV)

        IF (NCONF/100.EQ.1 .OR. NCONF/100.EQ.3) THEN
          NSC2EVOU=0
          NSC2EVOV=0
          NSC2EVOT=0
          NSC2EVOQ=0
          NSC2EVOS=0
          DO J = NDGSA,NDGEN
            CALL EVASGN(NSC2EVOU(J))
            CALL EVASGN(NSC2EVOV(J))
            CALL EVASGN(NSC2EVOT(J))
            CALL EVASGN(NSC2EVOQ(J))
            CALL EVASGN(NSC2EVOS(J))
          ENDDO
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*     2. INITIALIZE YOMSC2.
!         -----------------

!*     2.1   CONTROL FOR SCAN2, START ADRESSES FOR ROWS IN BUFFERS ETC.

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

      IF (LMESSP) THEN
        IPROMAG=0
        DO JL=1,NDGLL
          IPROMAG=IPROMAG+NLOEN(JL)+3
        ENDDO
        NPROMAG=IPROMAG+1-MOD(IPROMAG,2)
      ELSE
        NPROMAG=NPROMA
      ENDIF

      IGL = 0
      IST1 = 1
      IEN1 = NDGLL

      IGLSTA = NDGSAL - 1
      IGLEND = IGLSTA
      IF (LMESSP) THEN
        IEN = NDGLL
      ELSE
        IEN = NDGEN
      ENDIF
      ISP = IGLSTA

!    The definitions set in the following loop refer to fourier-space
!    ----------------------------------------------------------------

      IDWIDE=NDGLG/2
      IF (LMESSP) THEN
        ALLOCATE(NSLBCT (8,NDGSAL-IDWIDE:NDGLL+IDWIDE))
        ALLOCATE(NSTABUF(NDGSAL-IDWIDE:NDGLL+IDWIDE))
        ALLOCATE(NLATPBF(NDGSAL-IDWIDE:NDGLL+IDWIDE))
      ELSE
        ALLOCATE(NSLBCT (8,NDGSAG:NDGENG))
        ALLOCATE(NSTABUF(NDGSAG:NDGENG))
        ALLOCATE(NLATPBF(NDGSAG:NDGENG))
      ENDIF

      IF (LLP) WRITE(IU,9) 'NSLBCT   ',SIZE(NSLBCT),SHAPE(NSLBCT)
      IF (LLP) WRITE(IU,9) 'NSTABUF  ',SIZE(NSTABUF),SHAPE(NSTABUF)
      IF (LLP) WRITE(IU,9) 'NLATPBF  ',SIZE(NLATPBF),SHAPE(NLATPBF)

      NSLBCT(:,:)=-999

      IF (LMESSP) THEN
        ISTA=1
        IEND=NDGLL
      ELSE
        ISTA=NDGSA
        IEND=NDGEN
      ENDIF

      DO JGL = ISTA,IEND
        IGL = JGL
        ISP = ISP + 1
        NSTABUF(ISP) = 1
        IF (LELAM .AND. ((NCONF.EQ.401).OR.(NCONF.EQ.501).OR.
     &                   (NCONF.EQ.601).OR.
     &                   (NCONF.EQ.801.AND..NOT.L801TL))
     &      .AND. (NECOTL.EQ.0.AND.NECOAD.EQ.0)) THEN
          NDIST  (ISP)=NSTABUF(ISP) + 1
          NDIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
        ELSE 
          NDIST  (ISP)=NSTABUF(ISP) + MAX(1,NDLUN)
          NDIEND (ISP)=NSTABUF(ISP) + MIN(NLOEN(ISP),NDLUX)
        ENDIF
        NCIST  (ISP)=NSTABUF(ISP) + 1
        NCIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
        NLATPBF(ISP) = JGL
        IGLSTA = IGLEND + 1
        IGLEND = IGLSTA
        IGLLEN = NLOEN(IGLSTA) + 3
 211    CONTINUE
        IF (IGLEND+1 .LE. IEN)THEN
          IF( LMESSP )THEN
            IPROMA = NPROMAG
          ELSE
!    ***make smaller packets at the end to avoid out-of-balance
            IF (IEN-IGLEND.LE.MIN(2*NTASKS,NDGNH) .AND. NCONF.EQ.1) THEN
              IPROMA = NPROMA/NTASKS
            ELSE
              IPROMA = NPROMA
            ENDIF
          ENDIF   

          IF (IGLLEN + NLOEN(IGLEND+1) + 3 .LE. IPROMA) THEN
            IGLEND = IGLEND + 1
            ISP = ISP + 1
            NSTABUF(ISP) = 1 + IGLLEN
            IF (LELAM .AND. ((NCONF.EQ.401).OR.(NCONF.EQ.501).OR.
     &                       (NCONF.EQ.601).OR.
     &                       (NCONF.EQ.801.AND..NOT.L801TL))
     &          .AND. (NECOTL.EQ.0.AND.NECOAD.EQ.0)) THEN
              NDIST  (ISP)=NSTABUF(ISP) + 1
              NDIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
            ELSE
              NDIST  (ISP)=NSTABUF(ISP) + MAX(1,NDLUN)
              NDIEND (ISP)=NSTABUF(ISP) + MIN(NLOEN(ISP),NDLUX)
            ENDIF
            NCIST  (ISP)=NSTABUF(ISP) + 1
            NCIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
            NLATPBF(ISP) = JGL
            IGLLEN = IGLLEN + NLOEN(IGLEND) + 3
            GOTO 211
          ENDIF
        ENDIF

!    *** FIRST AND LAST ROW OF PACKET ***
        NSLBCT(1,JGL) = IGLSTA
        NSLBCT(2,JGL) = IGLEND

!    *** PACKET USED IN NON - LAGGED MODE OR NOT ***
        IF (IGLEND.GE.IST1 .AND. IGLSTA.LE.IEN1) THEN
          NSLBCT(3,JGL) = 1
        ELSE
          NSLBCT(3,JGL) = 0
        ENDIF

!    *** PACKET USED IN LAGGED MODE OR NOT ***
        IF (IGLEND.GE.1 .AND. IGLSTA.LE.NDGL) THEN
          NSLBCT(4,JGL) = 1
        ELSE
          NSLBCT(4,JGL) = 0
        ENDIF

        IF (IGLEND.EQ.IEN) EXIT
      ENDDO
      NSLBR = IGL

!*        2.2   INTERPOLATION BUFFERS SETUP, NUMBER OF BUFFERS ETC.

!     -- Computation of NSLWIDE, NSLB1, NSLB2, NOBB1, NFLDOBB1.

      IF (NCONF/100.EQ.2  .OR. NCONF/10.EQ.12 .OR.
     &    NCONF/10 .EQ.32 .OR. NCONF/10.EQ.42 .OR.
     &    NCONF/10 .EQ.52 .OR. NCONF/10.EQ.62 .OR.
     &    NCONF/10 .EQ.82 ) THEN
        LL2D = .TRUE.
      ELSE
        LL2D = .FALSE.
      ENDIF

      IF ( NCONF/100 .EQ. 7 ) THEN

!        configurations between 700 and 799.

        NSLWIDE = 3
        NSLB1 = 0
        NFLDSLB1 = 0
        NSLB2 = 0
        NFLDSLB2 = 0
        CALL SUSIZBUF(NSLWIDE, ISLWID2, NOBB1)
        NOBB1=MAX(1,NOBB1)
        NFLDOBB1 = 8*NFLEVG + 14
        NFLDOBB1 = NFLDOBB1 + 2 + NVCLIX
        NFLDOBB1 = NFLDOBB1 + 2*NFLEVG + 1
        IF (LSOLV) NFLDOBB1 = NFLDOBB1 + 4
        NBFLDA = 0

      ELSE

!        configurations between 1 and 699 or between 801 and 999.

        IF (LSLAG) THEN
          IF (LTWOTL) THEN
            ZLTRAJ=1.
          ELSE
            ZLTRAJ=2.
          ENDIF
          IF (LELAM) THEN
            ISLWM2=INT(ZLTRAJ*VMAX2*TSTEP*RSTRET/MIN(EDELX,EDELY))
            NSLWIDE = ISLWM2 + 2
          ELSE
            ZDL=ZLTRAJ*VMAX2*TSTEP*RSTRET/RA
            IF (ZDL.GT.(0.5*RPI)) THEN
              WRITE(NULOUT,*) 
     &           'VMAX2 OR TSTEP TOO BIG, TAKE LOWER VALUES.'
              CALL ABOR1('SUSC2: ABOR1 CALLED')
            ENDIF
            ZISLWM2 = ZDL * (REAL(NDGL) + 0.5)/RPI
            ISLWM2 = ZISLWM2
            NSLWIDE = ISLWM2 + NDGSUR
!            ----------------------------------------------------------
!            recompute VMAX1, VMAX2 to take full advantage of NSLWIDE:
            ZDL = REAL(ISLWM2 + 1) * RPI/(REAL(NDGL) + 0.5)
            IF (TSTEP.NE.0.) THEN
              VMAX2 = ZDL * RA/(ZLTRAJ * TSTEP * RSTRET)
              VMAX1 = 0.9 * VMAX2
              WRITE(NULOUT,'('' REVISED VALUES:'', 
     &           '' VMAX1  = '',F6.2,'' VMAX2  = '',F6.2)') VMAX1,VMAX2
            ENDIF
!            ----------------------------------------------------------
          ENDIF
          CALL SUSIZBUF(NSLWIDE, ISLWID2, NSLB1)
          NSLB1=MAX(1,NSLB1)
          IF (NSLB1.GT.NDGL) THEN
            WRITE (NULOUT,*)
     &         'VMAX2 OR TSTEP TOO BIG, TAKE LOWER VALUES'
            CALL ABOR1('SUSC2: ABOR1 CALLED')
          ENDIF
          IF (LMESSP) THEN
            NSLB2=1
          ELSE
            NSLB2 = NTASKS + NSLWIDE + 2
!!! - this is new:
            IF (NCONF.EQ.421) THEN
              NSLB2=MAX(NSLB1,NSLB2)
            ENDIF
          ENDIF

          IF (LOBSC1) THEN
            NOBB1 = NSLB1
            NFLDOBB1 = 8 * NFLEVG + 22
          ELSE
            NOBB1 = 0
            NFLDOBB1 = 0
          ENDIF

        ELSE

          IF (LOBSC1 .OR. NCONF/100.EQ.1 .OR. NCONF/100.EQ.3) THEN
            NSLWIDE = 3
            CALL SUSIZBUF(NSLWIDE, ISLWID2, NOBB1)
            NOBB1=MAX(1,NOBB1)
            IF (LOBSC1) THEN
              NFLDOBB1 = (10 + NFPASS) * (NFLEVG + 2) + 4
            ELSEIF (NCONF/100.EQ.1 .OR. NCONF/100.EQ.3) THEN
              NFLDOBB1 = 8*NFLEVG + 22
            ENDIF
            IF (LSOLV) NFLDOBB1 = NFLDOBB1 + 4
          ELSE
            NSLWIDE = 0
            NOBB1 = 0
            NFLDOBB1 = 0
          ENDIF
          NSLB1 = 0
          IF (LMESSP) THEN
            NSLB2 = 1
          ELSE
            NSLB2 = NTASKS + NSLWIDE + 2
          ENDIF

        ENDIF

        NSLB1=MAX(1,NSLB1)
        NSLB2=MAX(1,NSLB2)

        IF (LL2D) THEN
          CALL SUSLB2
        ELSE
          CALL SUSLB
        ENDIF 

      ENDIF

      IF( NSLWIDE.GT.IDWIDE )THEN
        WRITE(NULOUT,'('' SUSC2: NSLWIDE.GT.IDWIDE, '',2I6)')
     &     NSLWIDE,IDWIDE
        CALL ABOR1(' SUSC2: NSLWIDE.GT.IDWIDE')
      ENDIF

!     -- Computation of NFPWIDE and NFPB1.

      IF (LFPOS) THEN
        IF (LFPOSBUF) THEN
          NFPWIDE=3
        ELSE
          NFPWIDE=0
        ENDIF
        CALL SUSIZBUF(NFPWIDE, IFPWID2, NFPB1)
        NFPB1=MAX(1,NFPB1)
      ELSE
        NFPWIDE=0
        NFPB1=0
      ENDIF
      ITASKNH = (NTASKS-1) / 2
      NFPB2 = NFPB1
      IF (.NOT.LMESSP) THEN
        IF (((NFPWIDE + ITASKNH).GT.NDGNH).OR.(NFPB1.GT.NDGLG)) THEN
          CALL ABOR1 (' SUSC2: NFPWIDE TOO BIG !!')
        ENDIF
      ENDIF
      IF( NFPWIDE.GT.IDWIDE )THEN
        WRITE(NULOUT,'('' SUSC2: NFPWIDE.GT.IDWIDE, '',2I6)')
     &     NFPWIDE,IDWIDE
        CALL ABOR1(' SUSC2: NFPWIDE.GT.IDWIDE')
      ENDIF

!     -- Allocate arrays based on NSLWIDE and initialised in SLCSET,
!        call SLCSET. Arrays NSLSENDPOS, NSLRECVPOS, NSENDPTR, NRECVPTR,
!        and NSLCOMM are useless and not initialised if NPROC=1.

      IF (LSLAG.OR.LOBS.OR.NCONF/100.EQ.7) THEN  ! WHAT ABOUT LOBSC1 ???
        IF (LMESSP.OR.NCONF.EQ.131) THEN
          ALLOCATE(NSLSTA(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
          IF (LLP) WRITE(IU,9) 'NSLSTA   ',SIZE(NSLSTA),SHAPE(NSLSTA)
          ALLOCATE(NSLONL(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
          IF (LLP) WRITE(IU,9) 'NSLONL   ',SIZE(NSLONL),SHAPE(NSLONL)
          ALLOCATE(NSLOFF(NDGSAL-NSLWIDE:NDGENL+NSLWIDE))
          IF (LLP) WRITE(IU,9) 'NSLOFF   ',SIZE(NSLOFF),SHAPE(NSLOFF)
        ENDIF
        IF (LMESSP) THEN
          ALLOCATE(NSLEXT(1-NDLON:NDLON+NDLON,
     &                    1-NSLWIDE:NDGENL+NSLWIDE))
          ALLOCATE(NSLCORE(NGPTOT)) ! also for nconf=131 ???
          IF(LLP)WRITE(IU,9) 'NSLCORE  ',SIZE(NSLCORE  ),SHAPE(NSLCORE)
          IF (NPROC.GT.1) THEN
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
          CALL SLCSET('SL',NSLWIDE,ISLRPTSUR,ISLSPTSUR,
     &                NSLSTA,NSLONL,NSLOFF,NSLEXT,NSLCORE,NASLB1,
     &                NSLPROCS,NSLMPBUFSZ,NSLRPT,NSLSPT,
     &                ISLSENDPOS,ISLRECVPOS,ISENDPTR,IRECVPTR,ISLCOMM)
          IF (NPROC.GT.1) THEN
            ALLOCATE(NSLSENDPOS(NSLSPT))
            IF (LLP) WRITE(IU,9) 'NSLSENDPOS',SIZE(NSLSENDPOS),
     &                                        SHAPE(NSLSENDPOS)
            ALLOCATE(NSLRECVPOS(NSLRPT))
            IF (LLP) WRITE(IU,9) 'NSLRECVPOS',SIZE(NSLRECVPOS),
     &                                        SHAPE(NSLRECVPOS)
            ALLOCATE(NSENDPTR(NSLPROCS+1))
            IF (LLP) WRITE(IU,9) 'NSENDPTR  ',SIZE(NSENDPTR  ),
     &                                        SHAPE(NSENDPTR  )
            ALLOCATE(NRECVPTR(NSLPROCS+1))
            IF (LLP) WRITE(IU,9) 'NRECVPTR  ',SIZE(NRECVPTR  ),
     &                                        SHAPE(NRECVPTR  )
            ALLOCATE(NSLCOMM(NSLPROCS))
            IF (LLP) WRITE(IU,9) 'NSLCOMM   ',SIZE(NSLCOMM   ),
     &                                        SHAPE(NSLCOMM   )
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
        ELSE
          ALLOCATE(NSLEXT(0:NDLON+2,NDGSAG:NDGENG))
          DO JGL=NDGSAG,NDGENG
            DO JL=0,NDLON+2
              NSLEXT(JL,JGL)=JL
            ENDDO
          ENDDO
          NASLB1=0
        ENDIF
        IF (LLP) WRITE(IU,9) 'NSLEXT   ',SIZE(NSLEXT),SHAPE(NSLEXT)

      ENDIF

!     -- Allocate arrays based on NFPWIDE and initialised in SLCSET,
!        call SLCSET.  Arrays NFPSENDPOS, NFPRECVPOS, NFPSENDPTR, NFPRECVPTR,
!        and NFPCOMM are useless and not initialised if NPROC=1.

      IF (LFPOS) THEN

        IF (LMESSP) THEN
          ALLOCATE(NFPSTA(NDGSAL-NFPWIDE:NDGENL+NFPWIDE))
          IF (LLP) WRITE(IU,9) 'NFPSTA   ',SIZE(NFPSTA),SHAPE(NFPSTA)
          ALLOCATE(NFPONL(NDGSAL-NFPWIDE:NDGENL+NFPWIDE))
          IF (LLP) WRITE(IU,9) 'NFPONL   ',SIZE(NFPONL),SHAPE(NFPONL)
          ALLOCATE(NFPOFF(NDGSAL-NFPWIDE:NDGENL+NFPWIDE))
          IF (LLP) WRITE(IU,9) 'NFPOFF   ',SIZE(NFPOFF),SHAPE(NFPOFF)
          ALLOCATE(NFPEXT(1-NDLON:NDLON+NDLON,
     &                    1-NFPWIDE:NDGENL+NFPWIDE))
          ALLOCATE(NFPCORE(NGPTOT))
          IF(LLP)WRITE(IU,9) 'NFPCORE  ',SIZE(NFPCORE  ),SHAPE(NFPCORE)
          IF (NPROC.GT.1) THEN
            IFPRPTSUR=NGPTOTG
            IFPSPTSUR=2*NGPTOTG
          ELSE
            IFPRPTSUR=0
            IFPSPTSUR=0
          ENDIF
          ALLOCATE(IFPSENDPOS(IFPSPTSUR))
          ALLOCATE(IFPRECVPOS(IFPRPTSUR))
          ALLOCATE(IFPSENDPTR(NPROC+1))
          ALLOCATE(IFPRECVPTR(NPROC+1))
          ALLOCATE(IFPCOMM(NPROC))
          CALL SLCSET('FP',NFPWIDE,IFPRPTSUR,IFPSPTSUR,
     &                NFPSTA,NFPONL,NFPOFF,NFPEXT,NFPCORE,NAFPB1,
     &                NFPPROCS,NFPMPBUFSZ,NFPRPT,NFPSPT,IFPSENDPOS,
     &                IFPRECVPOS,IFPSENDPTR,IFPRECVPTR,IFPCOMM)
          IF (NPROC.GT.1) THEN
            ALLOCATE(NFPSENDPOS(NFPSPT))
            IF (LLP) WRITE(IU,9) 'NFPSENDPOS',SIZE(NFPSENDPOS),
     &                                        SHAPE(NFPSENDPOS)
            ALLOCATE(NFPRECVPOS(NFPRPT))
            IF (LLP) WRITE(IU,9) 'NFPRECVPOS',SIZE(NFPRECVPOS),
     &                                        SHAPE(NFPRECVPOS)
            ALLOCATE(NFPSENDPTR(NFPPROCS+1))
            IF (LLP) WRITE(IU,9) 'NFPSENDPTR',SIZE(NFPSENDPTR),
     &                                        SHAPE(NFPSENDPTR)
            ALLOCATE(NFPRECVPTR(NFPPROCS+1))
            IF (LLP) WRITE(IU,9) 'NFPRECVPTR',SIZE(NFPRECVPTR),
     &                                        SHAPE(NFPRECVPTR)
            ALLOCATE(NFPCOMM(NFPPROCS))
            IF (LLP) WRITE(IU,9) 'NFPCOMM   ',SIZE(NFPCOMM   ),
     &                                        SHAPE(NFPCOMM   )
            NFPSENDPOS(1:NFPSPT)=IFPSENDPOS(1:NFPSPT)
            NFPRECVPOS(1:NFPRPT)=IFPRECVPOS(1:NFPRPT)
            NFPSENDPTR(1:NFPPROCS+1)=IFPSENDPTR(1:NFPPROCS+1)
            NFPRECVPTR(1:NFPPROCS+1)=IFPRECVPTR(1:NFPPROCS+1)
            NFPCOMM(1:NFPPROCS)=IFPCOMM(1:NFPPROCS)
          ENDIF
          IF(ALLOCATED(IFPSENDPOS)) DEALLOCATE(IFPSENDPOS)
          IF(ALLOCATED(IFPRECVPOS)) DEALLOCATE(IFPRECVPOS)
          IF(ALLOCATED(IFPSENDPTR)) DEALLOCATE(IFPSENDPTR)
          IF(ALLOCATED(IFPRECVPTR)) DEALLOCATE(IFPRECVPTR)
          IF(ALLOCATED(IFPCOMM)) DEALLOCATE(IFPCOMM)
        ELSE
          ALLOCATE(NFPEXT(0:NDLON+2,NDGSAG:NDGENG))
          DO JGL=NDGSAG,NDGENG
            DO JL=0,NDLON+2
              NFPEXT(JL,JGL)=JL
            ENDDO
          ENDDO
          NAFPB1=0
        ENDIF
        IF (LLP) WRITE(IU,9) 'NFPEXT   ',SIZE(NFPEXT),SHAPE(NFPEXT)

      ELSE
!       Security:
        NAFPB1=0
      ENDIF

!     -- Now we know NSLWIDE and NFPWIDE,
!        we can compute NSLBCT(5,.) to NSLBCT(8,.).
!        NSLBCT(5,.) and NSLBCT(6,.) are used for SL or obs interpolations.
!        NSLBCT(7,.) and NSLBCT(8,.) are used for FULL-POS interpolations.
!        Useless for DM code (?).

      DO J1 = NDGSA,NSLBR
        NSLBCT(5,J1) = 0
        NSLBCT(6,J1) = 0
        NSLBCT(7,J1) = 0
        NSLBCT(8,J1) = 0
        DO J2 = NDGSA,NSLBR
          IST = MAX(1,MAX(NDGUN,NSLBCT(1,J2)))
          IEN = MIN(NDGL,MIN(NDGUX,NSLBCT(2,J2)))
          ISTP = MAX(IST1,NSLBCT(1,J2))
          IENP = MIN(IEN1,NSLBCT(2,J2))
          IF (IEN.GE.IST) THEN
            IJ3S = MAX(MAX(NDGUN,NDGSA),IST-NSLWIDE)
            IJ3E = MIN(MIN(NDGUX,NDGEN),IEN+NSLWIDE)
            DO J3 = IJ3S,IJ3E
              IF (J3.GE.NSLBCT(1,J1) .AND. J3.LE.NSLBCT(2,J1)) THEN
                NSLBCT(5,J1) = NSLBCT(5,J1) + 1
              ENDIF
            ENDDO
          ENDIF
          IF (IENP.GE.ISTP) THEN
            DO J3 = MAX(NDGSA,ISTP),MIN(NDGEN,IENP)
              IF (J3.GE.NSLBCT(1,J1) .AND. J3.LE.NSLBCT(2,J1)) THEN
                NSLBCT(6,J1) = NSLBCT(6,J1) + 1
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        IF (LFPOS) THEN
          IF (NFPWIDE.EQ.0) THEN
            IDGUN=NDGSA
            IDGUX=NDGEN
          ELSE
            IDGUN=NDGUN
            IDGUX=NDGUX
          ENDIF
          DO J2 = NDGSA,NSLBR
            IST = MAX(1,MAX(IDGUN,NSLBCT(1,J2)))
            IEN = MIN(NDGL,MIN(IDGUX,NSLBCT(2,J2)))
            ISTP = MAX(IST1,NSLBCT(1,J2))
            IENP = MIN(IEN1,NSLBCT(2,J2))
            IJ3S = MAX(MAX(IDGUN,NDGSA),IST-NFPWIDE)
            IJ3E = MIN(MIN(IDGUX,NDGEN),IEN+NFPWIDE)
            IF (IEN.GE.IST) THEN
              DO J3 = IJ3S,IJ3E
                IF (J3.GE.NSLBCT(1,J1).AND.J3.LE.NSLBCT(2,J1)) THEN
                  NSLBCT(7,J1) = NSLBCT(7,J1) + 1
                  NSLBCT(8,J1) = NSLBCT(8,J1) + 1
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     -- Now we know NSLWIDE and NFPWIDE,
!        we can reallocate arrays dimensioned by NSLWIDE or NFPWIDE
!        if distributed memory.

      IF (LMESSP) THEN

        IF (LFPOS) THEN
          IMAXWIDE=MAX(NSLWIDE,NFPWIDE)
        ELSE
          IMAXWIDE=NSLWIDE
        ENDIF

!       ** arrays used only in semi-Lagrangian and observation 
!          interpolations: currently NSLWIDE is kept for dimension.
        DEALLOCATE(NLOEN)
        DEALLOCATE(NMEN)
        ALLOCATE(NLOEN  (NDGSAL-NSLWIDE:NDGLL+NSLWIDE))
        IF(LLP)WRITE(IU,9) 'NLOEN    ',SIZE(NLOEN    ),SHAPE(NLOEN    )
        ALLOCATE(NMEN   (NDGSAL-NSLWIDE:NDGLL+NSLWIDE))
        IF(LLP)WRITE(IU,9) 'NMEN     ',SIZE(NMEN     ),SHAPE(NMEN     )

        DO JGLLOC=NDGSAL-NSLWIDE,NDGLL+NSLWIDE
          IGLGLO=NPTRLS(MYSETW)+JGLLOC-1
          IF( IGLGLO.GE.NDGSAG.AND.IGLGLO.LE.NDGENG )THEN
            NLOEN(JGLLOC)=NLOENG(IGLGLO)
            NMEN (JGLLOC)=NMENG(IGLGLO)
          ENDIF
        ENDDO

!       ** arrays used in semi-Lagrangian, observation and FULL-POS
!          interpolations: IMAXWIDE is used for dimension.
        ALLOCATE(ISLBCT (8,NDGSAL-IMAXWIDE:NDGLL+IMAXWIDE))
        ALLOCATE(ISTABUF(NDGSAL-IMAXWIDE:NDGLL+IMAXWIDE))
        ALLOCATE(ILATPBF(NDGSAL-IMAXWIDE:NDGLL+IMAXWIDE))
        DO JGLLOC=NDGSAL-IMAXWIDE,NDGLL+IMAXWIDE
          DO JJ=1,8
            ISLBCT (JJ,JGLLOC)=NSLBCT (JJ,JGLLOC)
          ENDDO
          ISTABUF(JGLLOC)=NSTABUF(JGLLOC)
          ILATPBF(JGLLOC)=NLATPBF(JGLLOC)
        ENDDO
        DEALLOCATE(NSLBCT)
        DEALLOCATE(NSTABUF)
        DEALLOCATE(NLATPBF)
        ALLOCATE(NSLBCT (8,NDGSAL-IMAXWIDE:NDGLL+IMAXWIDE))
        IF (LLP) WRITE(IU,9) 'NSLBCT   ',SIZE(NSLBCT),SHAPE(NSLBCT)
        ALLOCATE(NSTABUF(NDGSAL-IMAXWIDE:NDGLL+IMAXWIDE))
        IF (LLP) WRITE(IU,9) 'NSTABUF  ',SIZE(NSTABUF),SHAPE(NSTABUF)
        ALLOCATE(NLATPBF(NDGSAL-IMAXWIDE:NDGLL+IMAXWIDE))
        IF (LLP) WRITE(IU,9) 'NLATPBF  ',SIZE(NLATPBF),SHAPE(NLATPBF)
        DO JGLLOC=NDGSAL-IMAXWIDE,NDGLL+IMAXWIDE
          DO JJ=1,8
            NSLBCT (JJ,JGLLOC)=ISLBCT (JJ,JGLLOC)
          ENDDO
          NSTABUF(JGLLOC)=ISTABUF(JGLLOC)
          NLATPBF(JGLLOC)=ILATPBF(JGLLOC)
        ENDDO
        DEALLOCATE(ISLBCT )
        DEALLOCATE(ISTABUF)
        DEALLOCATE(ILATPBF)

      ENDIF

      LLINTERPSL=.FALSE.
      IF (LELAM) THEN
        IF (LSLAG) LLINTERPSL=.TRUE.
!???    IF (switch for observation interpolation ???) LLINTERPSL=.TRUE.
      ELSE
        IF(NDGSAG.LE.0.AND.NDGENG.GE.NDGLG+1) LLINTERPSL=.TRUE.
      ENDIF

      IF(LLINTERPSL)THEN
!       ** arrays used only in semi-Lagrangian and observation
!          interpolations: currently NSLWIDE is kept for dimension.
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
            RIPI0(JGL)=-1.D0
            RIPI1(JGL)= 1.D0
            RIPI2(JGL)=-1.D0
          ELSE
            IF(IGLGLO.GE.0.AND.IGLGLO.LE.NDGL) THEN
              ZD1=RLATIG(IGLGLO-1)-RLATIG(IGLGLO)
              ZD2=RLATIG(IGLGLO-1)-RLATIG(IGLGLO+1)
              ZD3=RLATIG(IGLGLO-1)-RLATIG(IGLGLO+2)
              ZD4=RLATIG(IGLGLO  )-RLATIG(IGLGLO+1)
              ZD5=RLATIG(IGLGLO  )-RLATIG(IGLGLO+2)
              ZD6=RLATIG(IGLGLO+1)-RLATIG(IGLGLO+2)

              RIPI0(JGL)=-1.D0/(ZD1*ZD4*ZD5)
              RIPI1(JGL)= 1.D0/(ZD2*ZD4*ZD6)
              RIPI2(JGL)=-1.D0/(ZD3*ZD5*ZD6)
            ENDIF
          ENDIF
          RLATI(JGL)=RLATIG(IGLGLO)
        ENDDO
      ENDIF

!     -- compute NLENSLB1, NLENSLB2, NLENOBB1,
!                NWEVSL1 , NWEVSL2 , NWEVOB1, NWEVFP1, NWEVFP2
!                (remark: NLENSLB1 and NLENSLB2 are currently useless)

      IF (LMESSP) THEN
        NLENSLB1 = NASLB1 * NFLDSLB1
        NLENSLB2 = NGPBLKS*NPROMA * NFLDSLB2
        NLENOBB1 = NGPBLKS*NPROMA * NFLDOBB1
      ELSE
        NLENSLB1 = NPROMA * NFLDSLB1
        NLENSLB2 = NPROMA * NFLDSLB2
        NLENOBB1 = NPROMA * NFLDOBB1
      ENDIF

      NWEVSL1 = 0
      NWEVSL2 = 0
      NWEVOB1 = 0
      NWEVFP1 = 0
      NWEVFP2 = 0

!     -- compute NDGSAH, NDGENH for SL or observation interpolations.

      IF (LMESSP) THEN
        NDGSAH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF
        NDGENH = MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
      ELSE
        NDGSAH = NDGSAG
        NDGENH = NDGENG
      ENDIF

!     -- compute NDGSAFPH, NDGENFPH for FULL-POS interpolations.

      IF (LMESSP) THEN
        NDGSAFPH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-NFPWIDE)-NFRSTLOFF
        NDGENFPH = MIN(NDGENG,NDGENL+NFRSTLOFF+NFPWIDE)-NFRSTLOFF
      ELSE
        NDGSAFPH = NDGSAG
        NDGENFPH = NDGENG
      ENDIF

!     -- compute NDHTSK for horizontal diagnostics.

      IF (LHDREP) THEN
        NDHTSK = NSLBR - NDGSA + 1
      ELSE
        NDHTSK = NTASKS
      ENDIF

!*     2.3   PRINTS ON OUTPUT

      IF (LOUTPUT) THEN
        WRITE(NULOUT,'('' COMMON YOMSC2'')')
        WRITE(NULOUT,'('' NPROMAG = '',I6,'' NSLBR =  '',I4)')
     &       NPROMAG,NSLBR
        IF (NPRINTLEV.GE.1) THEN
          WRITE(NULOUT,'(24(1X,I4))')
     &       (NSLBCT(1,JGL),NSLBCT(2,JGL),NSLBCT(3,JGL),NSLBCT(4,JGL),
     &        NSLBCT(5,JGL),NSLBCT(6,JGL),NSLBCT(7,JGL),NSLBCT(8,JGL),
     &        JGL=ISTA,IEND)
          WRITE(NULOUT,'('' NSTABUF,NLATPBF'')')
          WRITE(NULOUT,'(16(1X,I6))')
     &       (NSTABUF(JGL),NLATPBF(JGL),JGL=ISTA,IEND)
          WRITE(NULOUT,'('' NDIST  ,NDIEND '')')
          WRITE(NULOUT,'(16(1X,I6))')
     &       (NDIST(JGL),NDIEND(JGL),JGL=ISTA,IEND)
          WRITE(NULOUT,'('' NCIST  ,NCIEND '')')
          WRITE(NULOUT,'(16(1X,I6))')
     &       (NCIST(JGL),NCIEND(JGL),JGL=ISTA,IEND)
        ENDIF
        WRITE(NULOUT,'(''NSLWIDE ='',I4,'' NSLB1 ='',I4,'' NSLB2 ='',I4
     &       ,'' NOBB1 ='',I4,'' NFLDSLB1 ='',I4,'' NFLDSLB2 ='',I4
     &       ,'' NFLDOBB1 ='',I4,/,'' NLENSLB1 ='',I9,'' NLENSLB2 ='',I9
     &       ,'' NLENOBB1 ='',I9,'' NBDYSZ ='',I8)') NSLWIDE,NSLB1,NSLB2
     &       ,NOBB1,NFLDSLB1,NFLDSLB2
     &       ,NFLDOBB1,NLENSLB1,NLENSLB2
     &       ,NLENOBB1,NBDYSZ
        WRITE(NULOUT,'('' NBFLDA = '',I4)') NBFLDA
        WRITE(NULOUT,'('' NFPWIDE ='',I4
     &       ,'' NFPB1 = '',I4,'' NFPB2 = '',I4)')
     &        NFPWIDE,NFPB1,NFPB2
        WRITE(NULOUT,'(1X,A,I4,A,I4)')
     &        ' NDGSAH = ',NDGSAH,' NDGENH = ',NDGENH
        WRITE(NULOUT,'(1X,A,I4,A,I4)')
     &        ' NDGSAFPH = ',NDGSAFPH,' NDGENFPH = ',NDGENFPH
      ENDIF

!    -------------------------------------------------------------------
!*        3. INITIALIZE MEMORY BUFFERS.
!            -------------------------

!*        3.1   FOURIER

      IF( .NOT.LMESSP )THEN

        IF (.NOT.LIOFOU1 .AND. (NG3D0.NE.0.OR.NG3D1.NE.0)) THEN
          DO JGL = NDGSA,NDGEN
            NSTAGT0B(JGL) = -999
          ENDDO
          ISUMMEN = 0
          IFLDSGT0 = NFLILT0
          IFLDSGT1 = NG3D1 * NFLEVG + NG2D1
          IFLDFPOS = MAX(NFPGT0B,NFPGT1)
          IFLDS =  MAX(IFLDSGT0,IFLDSGT1,IFLDFPOS)
          DO JGL = 1,NDGL
            NSTAGT0B(JGL) = ISUMMEN * IFLDS
            ISUMMEN = ISUMMEN + 2 * (NMEN(JGL) + 1)
          ENDDO
          NLENGT0B = ISUMMEN * IFLDS
          ALLOCATE(GT0BUF(NLENGT0B))
          IF (LLP) WRITE(IU,9) 'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
        ENDIF

      ELSE

        IF(.NOT.LIOFOU1.AND.(NG3D0.NE.0.OR.NG3D1.NE.0)) THEN
          NFLDSGT0 = 2*(NFLILT0)
          NFLDSGT1 = 2*(NG3D1*NFLEVG+NG2D1)
          IFLDFPOS = 2*MAX(NFPGT0B,NFPGT1)
          
          IF( LFPOS ) THEN
            IFLDS0 = MAX(NFLDSGT0,IFLDFPOS)
            IFLDS1 = MAX(NFLDSGT1,IFLDFPOS)
          ELSE
            IFLDS0 = NFLDSGT0
            IFLDS1 = NFLDSGT1
          ENDIF

          DO J=1,NPRTRNS
            NLTSGTB(J)=0
          ENDDO
          DO JGL=1,NDGLL
            DO JM=0,NMEN(JGL)
              NLTSGTB(NPROCM(JM))=NLTSGTB(NPROCM(JM))+1
            ENDDO
          ENDDO
          DO JROCA=1,NPRTRW
            IF (JROCA.EQ.MYSETW) THEN
              NLTSFTB(JROCA)=-9999
            ELSE
              IPLAT = 0
              DO J=1,NULTPP(JROCA)
                ILAT = NPTRLS(JROCA)+J-1
                DO JM=1,NUMP
                  IF (ILAT .GT. NDGNH-NDGLU(MYMS(JM)) .AND.
     &                ILAT .LE. NDGNH+NDGLU(MYMS(JM))) THEN
                    IPLAT = IPLAT + 1
                  ENDIF
                ENDDO
              ENDDO
              NLTSFTB(JROCA)=IPLAT
            ENDIF
          ENDDO
          DO JROCA=1,NPRTRW
            IPOS=0
            DO JL=1,NULTPP(MYSETW)
              DO JML=NPTRMS(JROCA),NPTRMS(JROCA)+NUMPP(JROCA)-1
                IM=NALLMS(JML)
                IF (IM .LE. NMEN(JL)) THEN
                  NPNTGTB0(IM,JL)=IPOS
                  IPOS=IPOS+1
                ELSE
                  NPNTGTB0(IM,JL)=-99
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ELSE
          NLENGT0B=1
        ENDIF

        IF(.NOT.LIOFOU2.AND.NG3D1.NE.0) THEN
          DO JROCA=1,NPRTRW
            IPOS=0
            DO JL=1,NULTPP(JROCA)
              IGL = NPTRLS(JROCA) + JL - 1
              DO J=1,NUMP
                IM=MYMS(J)
                IF (IM .LE. NMENG(IGL)) THEN
                  NPNTGTB1(J,IGL)=IPOS
                  IPOS=IPOS+1
                ELSE
                  NPNTGTB1(J,IGL)=-99
                ENDIF
              ENDDO
            ENDDO
          ENDDO
          IF (NPHASE .EQ. 1) THEN
            IAUX0=0
            IAUX1=0
            DO JROCA=1,NPRTRNS-1
              I1 = MYSENDSETA(JROCA)
              I2 = MYRECVSETA(JROCA)
              DO J=1,NPRTRNS-1
                IF(MYSENDSETA(J).EQ.I2) I3 =MYRECVSETA(J)
              ENDDO
              IAUX0=MAX(NLTSFTB(I1),NLTSGTB(I2),IAUX0)
              IAUX1=MAX(NLTSGTB(I2),NLTSFTB(I3),IAUX1)
            ENDDO
            IAUX0=MAX(NLTSGTB(MYSETA),IAUX0)
            IAUX1=MAX(NLTSGTB(MYSETA),IAUX1)
          ELSE
            DO J=1,NPRTRNS
              DO J1=1,NPRTRNS
                NLENGB(J1,J) = 0
              ENDDO
            ENDDO
            DO JGL=1,NDGL
              DO JM=0,NMENG(JGL)
                NLENGB(NPROCM(JM),NPROCL(JGL))=
     &              NLENGB(NPROCM(JM),NPROCL(JGL))+1
              ENDDO
            ENDDO
            IAUX = 0
            DO J=1,NPRTRNS
              DO J1=1,NPRTRNS
                IAUX = MAX(NLENGB(J1,J),IAUX)
              ENDDO
            ENDDO
            IAUX0=IAUX
            IAUX1=IAUX
          ENDIF
          DO J=1,NPRTRNS+1
            NSTAGT0B(J) = (J-1)*IAUX0
            NSTAGT1B(J) = (J-1)*IAUX1
          ENDDO
          NLENGT0B=IAUX0*NPRTRNS*IFLDS0
          NLENGT1B=IAUX1*NPRTRNS*IFLDS1
          NLENGT0B1=IAUX0*NPRTRNS
          NLENGT1B1=IAUX1*NPRTRNS
        ELSE
          NLENGT1B=1
        ENDIF

!cli fix
        IF (.NOT.LIOFOU15.AND.NG3D5.NE.0) THEN
          NSTAGT5B(:) = NSTAGT0B(:)
        ENDIF
        NLENGT5B = NLENGT0B
!cli fix

!     call trmtol with 0 fields to transpose, to initialise mstabf

        CALL TRMTOL(ZDUM,1,NLTSGTB,NLTSFTB,NSTAGT0B,0)

        IF (LOUTPUT) THEN
          WRITE(NULOUT,'('' OUTPUT FROM ROUTINE SUSC2 '')')
          WRITE(NULOUT,'(''MYSETA,NLENGT0B, NLENGT1B '')')
          WRITE(NULOUT,'(1X,5I10)') MYSETA, NLENGT0B, NLENGT1B
          WRITE(NULOUT,'(''NSTAGT0B '')')
          WRITE(NULOUT,'(10I8)') NSTAGT0B(1:NPRGPNS)
          WRITE(NULOUT,'(''NSTAGT1B  '')')
          WRITE(NULOUT,'(10I8)') NSTAGT1B(1:NPRGPNS)
          WRITE(NULOUT,'(''NLTSGTB  '')')
          WRITE(NULOUT,'(10I8)') NLTSGTB(1:NPRTRNS)
          WRITE(NULOUT,'(''NLTSFTB  '')')
          WRITE(NULOUT,'(10I8)') NLTSFTB(1:NPRTRNS)
          IF (LMPDIAG) THEN
            WRITE(NULOUT,'(''NPNTGTB0 '')')
            DO JGL=1,NDGLL
              WRITE(NULOUT,'(10I8)') NPNTGTB0(0:NSMAX,JGL)
            ENDDO
            WRITE(NULOUT,'(''NPNTGTB1 '')')
            DO JGL=1,NDGL
              WRITE(NULOUT,'(10I8)') NPNTGTB1(1:NUMP,JGL)
            ENDDO
            IF (NPHASE.NE.1) THEN
              WRITE(NULOUT,'(''NLENGB '')')
              DO J=1,NPRGPNS
                WRITE(UNIT=NULOUT,FMT='(10I8)') NLENGB(J,1:NPRGPNS)
                WRITE(NULOUT,'(10I8)') NLENGB(J,1:NPRGPNS)
              ENDDO
            ENDIF
          ENDIF
          WRITE(NULOUT,'(''MSTABF '')')
          WRITE(NULOUT,'(10I8)') MSTABF(1:NPRGPNS)
        ENDIF

        IF(.NOT.LIOFOU15.AND.NG3D5.NE.0) THEN
          ALLOCATE(GT5BUF(NLENGT5B))
          IF (LLP) WRITE(IU,9)'GT5BUF   ',SIZE(GT5BUF),SHAPE(GT5BUF)
        ENDIF
      ENDIF

!*        3.2   UNFITED POST - PROCESSED FIELDS

      IF (.NOT.LIOGAUX .AND. NFPAUXB.GT.0) THEN
        DO JGL = NDGSAL,NDGENL
          NSTAAUXB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDGAUX = NFPAUXB
        DO JJPCT = NDGSAL,NSLBR
          NSTAAUXB(JJPCT) = ISUMMEN * IFLDGAUX
          IF ( .NOT.LMESSP )THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFGX - 1)/NPCKFGX
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF ( LMESSP )THEN
          IF (NPCKFGX.GT.1) CALL ABOR1('SUSC2: NPCKFGX.GT.1')
          NLENAUXB = NGPTOT  * IFLDGAUX
        ELSE
          NLENAUXB = ISUMMEN * IFLDGAUX
        ENDIF
      ELSE
        NLENAUXB = 0
      ENDIF

!*        3.3   TIMESTEP T - DT

!*        3.3.1   TIMESTEP T - DT FOR GRIDPOINT 

      IF (.NOT.LIOTMDT .AND. (NG3D9.NE.0.OR.NG2D9.NE.0) ) THEN
        DO JGL = NDGSAL,NDGENL
          NSTAGT9B(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGT9 = NG3D9 * NFLEVG + NG2D9
        DO JJPCT = NDGSAL,NSLBR
          NSTAGT9B(JJPCT) = ISUMMEN * IFLDSGT9
          IF (.NOT.LMESSP) THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFT9 - 1)/NPCKFT9
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          ILEN=0
          DO JL=1,NGPTOT,NPROMA
            IS=MIN(NGPTOT-JL+1,NPROMA)
            ILEN=ILEN+(IS+NPCKFT9-1)/NPCKFT9
          ENDDO
          NLENGT9B = ILEN  * IFLDSGT9
        ELSE
          NLENGT9B = ISUMMEN * IFLDSGT9
        ENDIF
        ALLOCATE(GT9BUF(NLENGT9B))
        IF (LLP) WRITE(IU,9) 'GT9BUF   ',SIZE(GT9BUF),SHAPE(GT9BUF)
      ENDIF

!*        3.3.2   TIMESTEP T-DT FOR TRAJECTORY 
!                 (PHYSICS OR SIMPLIFIED PHYSICS OR NH DYNAMICS)

      IF((.NOT.LIOTRPH.AND.LETRAJP).OR.(.NOT.LIOTRPS.AND.LTRAJPS))THEN
        DO JGL = NDGSAL,NDGENL
          NSTAGT95B(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGT95 = NG3D95*NFLEVG+NG3P95*(NFLEVG+1)+NG3S95*NCSS+NG2D95
        DO JJPCT = NDGSAL,NSLBR
          NSTAGT95B(JJPCT) = ISUMMEN * IFLDSGT95
          IF (.NOT.LMESSP) THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFT95 - 1)/NPCKFT95
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          ILEN=0
          DO JL=1,NGPTOT,NPROMA
            IS=MIN(NGPTOT-JL+1,NPROMA)
            ILEN=ILEN+(IS+NPCKFT95-1)/NPCKFT95
          ENDDO
          NLENGT95B = ILEN    * IFLDSGT95
        ELSE
          NLENGT95B = ISUMMEN * IFLDSGT95
        ENDIF
        ALLOCATE(TRAJPHYS(0:NSTOP,NLENGT95B))
        IF (LLP) WRITE(IU,9) 'TRAJPHYS ',SIZE(TRAJPHYS),SHAPE(TRAJPHYS)
      ENDIF

      IF(LNHDYN) THEN
        IF((.NOT.LIOTRPH.AND.LETRAJP).OR.(.NOT.LIOTRPS.AND.LTRAJPS))THEN
          DO JGL = NDGSAL,NDGENL
            NSTANH95B(JGL) = -999
          ENDDO
          ISUMMEN = 0
          IFLDSNH95 = NG3NH95*NFLEVG
          DO JJPCT = NDGSAL,NSLBR
            NSTANH95B(JJPCT) = ISUMMEN * IFLDSNH95
            IF (.NOT.LMESSP) THEN
              IGL1 = NSLBCT(1,JJPCT)
              IGL2 = NSLBCT(2,JJPCT)
              IST = NSTABUF(IGL1) + 1
              IEND = NSTABUF(IGL2) + NLOEN(IGL2)
              ILEN = IEND - IST + 1
              ILEN = (ILEN + NPCKFT95 - 1)/NPCKFT95
              ISUMMEN = ISUMMEN + ILEN
            ENDIF
          ENDDO
          IF (LMESSP) THEN
            ILEN=0
            DO JL=1,NGPTOT,NPROMA
              IS=MIN(NGPTOT-JL+1,NPROMA)
              ILEN=ILEN+(IS+NPCKFT95-1)/NPCKFT95
            ENDDO
            NLENNH95B = ILEN    * IFLDSNH95
          ELSE
            NLENNH95B = ISUMMEN * IFLDSNH95
          ENDIF
          ALLOCATE(TRAJNH(0:NSTOP,NLENNH95B))
          IF(LLP) WRITE(IU,9) 'TRAJNH ',SIZE(TRAJNH),SHAPE(TRAJNH)
        ENDIF
      ENDIF

      IF (.NOT.LIOTRPS.AND.LTRAJPS) THEN
        DO JGL = NDGSAL,NDGENL
          NSTAGTS5B(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGTS5 = NG2DS5
        DO JJPCT = NDGSAL,NSLBR
          NSTAGTS5B(JJPCT) = ISUMMEN * IFLDSGTS5
          IF (.NOT.LMESSP) THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFTS5 - 1)/NPCKFTS5
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          ILEN=0
          DO JL=1,NGPTOT,NPROMA
            IS=MIN(NGPTOT-JL+1,NPROMA)
            ILEN=ILEN+(IS+NPCKFTS5-1)/NPCKFTS5
          ENDDO
          NLENGTS5B = ILEN    * IFLDSGTS5
        ELSE
          NLENGTS5B = ISUMMEN * IFLDSGTS5
        ENDIF
        ALLOCATE(TRAJPHSF(0:NSTOP+1,NLENGTS5B))
        IF (LLP) WRITE(IU,9) 'TRAJPHSF ',SIZE(TRAJPHSF),SHAPE(TRAJPHSF)
      ENDIF

!*        3.3.3   TIMESTEP T-DT FOR TRAJECTORY 
!              (T/L OR ADJOINT OF SEMI-LAGRANGIAN)

!     Dirty!  (should really be set up elsewhere)
      LIOTRSL=.FALSE.
      NPCKFTSL=1
      NTRSLTYPE=2

      IF (NTRSLTYPE.LE.1) THEN
        IFLDSGTSL = 3           
      ELSEIF (NTRSLTYPE.EQ.2) THEN
        IFLDSGTSL = 10           
      ENDIF

      IF ((NCONF.EQ.421.OR.NCONF.EQ.521).
     &            AND.LSLAG.AND..NOT.LIOTRSL) THEN
        DO JGL = NDGSAL,NDGENL
          NSTAGTSLB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        DO JJPCT = NDGSAL,NSLBR
          NSTAGTSLB(JJPCT) = ISUMMEN * IFLDSGTSL
          IF (.NOT.LMESSP) THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFTSL - 1)/NPCKFTSL
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          ILEN=0
          DO JL=1,NGPTOT,NPROMA
            IS=MIN(NGPTOT-JL+1,NPROMA)
            ILEN=ILEN+(IS+NPCKFTSL-1)/NPCKFTSL
          ENDDO
          NLENGTSLB = ILEN    * IFLDSGTSL
        ELSE
          NLENGTSLB = ISUMMEN * IFLDSGTSL
        ENDIF
        ALLOCATE(TRAJSL(NLENGTSLB,0:NSTOP))
        IF (LLP) WRITE(IU,9) 'TRAJSL ',SIZE(TRAJSL),SHAPE(TRAJSL)
      ENDIF

!*        3.4   TRAJECTORY

      IF (.NOT.LMESSP.AND..NOT.LIOFOU15 .AND. NFLILT5.NE.0) THEN
        DO JGL = NDGSA,NDGEN
          NSTAGT5B(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGT5 = NFLILT5
        DO JGL = 1,NDGL
          NSTAGT5B(JGL) = ISUMMEN * IFLDSGT5
          ISUMMEN = ISUMMEN + 2 * (NMEN(JGL) + 1)
        ENDDO
        NLENGT5B = ISUMMEN * IFLDSGT5
        ALLOCATE(GT5BUF(NLENGT5B))
        IF (LLP) WRITE(IU,9) 'GT5BUF   ',SIZE(GT5BUF),SHAPE(GT5BUF)
      ENDIF

!*        3.5   ACCUMULATION OF DIABATIC TENDENCIES (actual all. in suall

! NFILTM, NFILTN ARE DEFINED IN HOUGH SPACE, ON THE REAL SPHERE
      IF (NSTTYP.EQ.1) THEN
        NWFADT = NFILTM + 1
      ELSE
        NWFADT = RSTRET * (NXMAX + 1) + 1
        NWFADT = MIN(NWFADT,NSMAX)
      ENDIF

      IF (.NOT.LIODTND  .AND.  LNMIRQ .AND. LNMIDB .AND. LTIDCEP) THEN
        DO JGL = NDGSA,NDGEN
          NSTAGTNB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        DO JJPCT = NDGSA,NSLBR
          NSTAGTNB(JJPCT) = ISUMMEN
          DO JGL = NSLBCT(1,JJPCT),NSLBCT(2,JJPCT)
            ISUMMEN = ISUMMEN + (3*NFLEVG+1)*2*MIN(NWFADT,NMEN(JGL))
          ENDDO
        ENDDO
        NLENGTNB = ISUMMEN

      ELSE
        NLENGTNB = 1
      ENDIF

!*        3.6   SURFACE WORK ARRAY

      IF (.NOT.LIOGPP .AND. NGP.NE.0) THEN
        DO JGL = NDGSAL,NDGENL
          NSTAGPPB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGP = NGP
        DO JJPCT = NDGSAL,NSLBR
          NSTAGPPB(JJPCT) = ISUMMEN * IFLDSGP
          IF (.NOT.LMESSP) THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFGP - 1)/NPCKFGP
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          ILEN=0
          DO JL=1,NGPTOT,NPROMA
            IS=MIN(NGPTOT-JL+1,NPROMA)
            ILEN=ILEN+(IS+NPCKFGP-1)/NPCKFGP
          ENDDO
          NLENGPPB = ILEN  * IFLDSGP
        ELSE
          NLENGPPB = ISUMMEN * IFLDSGP
        ENDIF
        ALLOCATE(GPPBUF(NLENGPPB))
        GPPBUF = 0.
        IF (LLP) WRITE(IU,9) 'GPPBUF   ',SIZE(GPPBUF),SHAPE(GPPBUF)
      ENDIF

!*        3.7   SURFACE WORK ARRAY (TRAJECTORY)

      IF (.NOT.LIOGP5 .AND. NGP5.NE.0) THEN
        DO JGL = NDGSA,NDGEN
          NSTAGP5B(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGP = NGP5
        DO JJPCT = NDGSA,NSLBR
          NSTAGP5B(JJPCT) = ISUMMEN * IFLDSGP
          IF (.NOT.LMESSP) THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFGP5 - 1)/NPCKFGP5
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          ILEN=0
          DO JL=1,NGPTOT,NPROMA
            IS=MIN(NGPTOT-JL+1,NPROMA)
            ILEN=ILEN+(IS+NPCKFGP5-1)/NPCKFGP5
          ENDDO
          NLENGP5B = ILEN    * IFLDSGP
        ELSE
          NLENGP5B = ISUMMEN * IFLDSGP
        ENDIF
        ALLOCATE(GP5BUF(NLENGP5B))
        IF (LLP) WRITE(IU,9) 'GP5BUF   ',SIZE(GP5BUF),SHAPE(GP5BUF)
      ENDIF

!*        3.8   FLUXES WORK ARRAYS

      IF (.NOT.LIOCFU .AND. LCUMFU) THEN
        DO JGL = NDGSA,NDGEN
          NSTAGFUB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGP = NFDCFU
        DO JJPCT = NDGSA,NSLBR
          NSTAGFUB(JJPCT) = ISUMMEN * IFLDSGP
          IF (.NOT.LMESSP) THEN
            ISUMMEN = ISUMMEN + NPROMA
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          NLENGFUB=NGPTOT*IFLDSGP
        ELSE
          NLENGFUB=ISUMMEN*IFLDSGP
        ENDIF
        ALLOCATE(GFUBUF(NLENGFUB))
        GFUBUF = 0.
        IF (LLP) WRITE(IU,9) 'GFUBUF   ',SIZE(GFUBUF),SHAPE(GFUBUF)
      ENDIF

      IF (.NOT.LIOXFU .AND. LXFU) THEN
        DO JGL = NDGSA,NDGEN
          NSTAXFUB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGP = NFDXFU
        DO JJPCT = NDGSA,NSLBR
          NSTAXFUB(JJPCT) = ISUMMEN * IFLDSGP
          IF (.NOT.LMESSP) THEN
            ISUMMEN = ISUMMEN + NPROMA
          ENDIF
        ENDDO
        IF (LMESSP) THEN
          NLENXFUB = NGPTOT  * IFLDSGP
        ELSE
          NLENXFUB = ISUMMEN * IFLDSGP
        ENDIF
        ALLOCATE(XFUBUF(NLENXFUB))
        XFUBUF = 0.
        IF (LLP) WRITE(IU,9) 'XFUBUF   ',SIZE(XFUBUF),SHAPE(XFUBUF)
      ENDIF

!*        3.9   ENHANCED DIFFUSION WORK ARRAYS

      ALLOCATE(VMAX(NFLEVG))
      IF (LLP) WRITE(IU,9) 'VMAX     ',SIZE(VMAX),SHAPE(VMAX)
      ALLOCATE(VCFL(NFLEVG))
      IF(LLP)WRITE(IU,9) 'VCFL     ',SIZE(VCFL     ),SHAPE(VCFL     )
      IF (LMESSP) THEN
        NVXTSK = 0
      ELSE
        NVXTSK = NSLBR - NDGSA + 1
        ALLOCATE(VMOXM(NFLEVG,NVXTSK))
        IF (LLP) WRITE(IU,9) 'VMOXM    ',SIZE(VMOXM),SHAPE(VMOXM)
      ENDIF

!*        3.10  TRANSMISSION COEFFICIENTS

!     -- IO scheme not coded --
      LLIOFOUTC=.FALSE.
!     -------------------------
      IF (.NOT.LLIOFOUTC .AND. (LRETC.OR.LWRTC)) THEN
        DO JGL = NDGSA,NDGEN
          NSTAGTCB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDS = NGTC
        DO JGL = 1,NDGL
          NSTAGTCB(JGL) = ISUMMEN * IFLDS
          ISUMMEN = ISUMMEN + 2 * (NMENTC(JGL) + 1)
        ENDDO
        NLENGTCB = ISUMMEN * IFLDS
        ALLOCATE(GTCBUF(NLENGTCB))
        IF (LLP) WRITE(IU,9) 'GTCBUF   ',SIZE(GTCBUF),SHAPE(GTCBUF)
      ENDIF

!    -------------------------------------------------------------------
!*        4. INITIALIZE MEMORY BUFFERS (CONT).
!            --------------------------------

!*        4.1   NMI

      IF (.NOT.LIOHOU .AND. .NOT.LNOINI) THEN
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
      IF (.NOT.LIOPIN .AND. .NOT.LNOINI .AND. LRPIMP) THEN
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

      IF (.NOT.LIOGPUA .AND. LGPUA) THEN
        DO JGL = NDGSAL,NDGENL
          NSTAGUB(JGL) = -999
        ENDDO
        ISUMMEN = 0
        IFLDSGU = NFGPUA
        DO JJPCT = NDGSAL,NSLBR
          NSTAGUB(JJPCT) = ISUMMEN * IFLDSGU
          IF ( .NOT. LMESSP )THEN
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFGU - 1)/NPCKFGU
            ISUMMEN = ISUMMEN + ILEN
          ENDIF
        ENDDO
        IF( LMESSP )THEN
          ILEN=0
          DO JL=1,NGPTOT,NPROMA
            IS=MIN(NGPTOT-JL+1,NPROMA)
            ILEN=ILEN+(IS+NPCKFGU-1)/NPCKFGU
          ENDDO
          NLENGUB = ILEN    * IFLDSGU
        ELSE
          NLENGUB = ISUMMEN * IFLDSGU
        ENDIF
        ALLOCATE(GPUABUF(NLENGUB))
        IF (LLP) WRITE(IU,9) 'GPUABUF  ',SIZE(GPUABUF),SHAPE(GPUABUF)
        GPUABUF(:)=0.0
      ENDIF

!*        4.2.5 GRIDPOINT WORKFILE FOR ANALYSIS/FORECAST ERRORS

      IF (LAVCGL .OR. NBGVECS.GT.0) THEN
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
          NANERADS = 34
          ALLOCATE(NANERADL(NANERADS))
          IF(LLP) WRITE(IU,9) 'NANERADL ',SIZE(NANERADL),SHAPE(NANERADL)
          NANERADL=
     &     (/    1, 2, 3, 4, 5, 6, 7, 8,   10,
     &          11,12,13,14,15,
     &                               28,29,30,
     &          31,32,33,34,35,36,37,38,39,40,
     &          41,42,43,44,45,46,47            /)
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
        NPCKFANE = 1
        NEXPBANE = 6

        IF (LIOANE) THEN
          IF(LMLTSK) THEN
            IUSERS = NTASKS+1
          ELSE
            IUSERS = 1
          ENDIF
          IMAXRECS = NDGEN-NDGSA+1
          CALL MIOOPEN(CIOANE,NIOANE,'RAW',IMAXRECS,IUSERS,LTRACEIO,
     &                 .TRUE.)
        ELSE
          ALLOCATE(NSTAANEB(NDGSA:NDGEN))
          IF(LLP) WRITE(IU,9) 'NSTAANEB ',SIZE(NSTAANEB),SHAPE(NSTAANEB)
          DO JGL = NDGSAL,NDGENL
            NSTAANEB(JGL) = -999
          ENDDO
          ISUMMEN = 0
          DO JJPCT = NDGSAL,NSLBR
            NSTAANEB(JJPCT) = ISUMMEN * NOANEF
            IF( .NOT.LMESSP )THEN
              IGL1 = NSLBCT(1,JJPCT)
              IGL2 = NSLBCT(2,JJPCT)
              IST  = NSTABUF(IGL1) + 1
              IEND = NSTABUF(IGL2) + NLOEN(IGL2)
              ILEN = IEND - IST + 1
              ILEN = (ILEN + NPCKFANE - 1)/NPCKFANE
              ISUMMEN = ISUMMEN + ILEN
            ENDIF
          ENDDO
          IF( LMESSP )THEN
            IF (NPCKFANE.GT.1) CALL ABOR1('SUSC2: NPCKFANE.GT.1')
            NLENANEB = NGPTOT  * NOANEF
          ELSE
            NLENANEB = ISUMMEN * NOANEF
          ENDIF
          ALLOCATE(ANEBUF(NLENANEB))
          IF (LLP) WRITE(IU,9) 'ANEBUF   ',SIZE(ANEBUF),SHAPE(ANEBUF)
          ANEBUF(:)=0.0
        ENDIF
      ENDIF

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     
!    ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSC2
