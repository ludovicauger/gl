SUBROUTINE SUSC2A

#include "tsmbkind.h"

USE YOMLUN   , ONLY :  NULOUT
USE YOMMP    , ONLY :  NPROCM  ,MYSETW   ,NULTPP   ,NPTRLS     ,&
            &NPTRMS   ,NUMPP   ,NALLMS   ,NPHASE   ,MYSENDSETA ,&
            &MYRECVSETA,MYSETA ,NPROCL   
USE YOMDIM   , ONLY :  NDGLL   ,NPROMAG  ,NPROMA   ,NDGSAL     ,&
            &NDGLG   ,NDGENG   ,NDGSAG   ,NDLUNG   ,NDLUXG     ,&
            &NDGNH    ,NG3D0   ,NXMAX    ,&
            &NG3D1    ,NFLILT0 ,NFLEVG   ,NG2D1    ,NFPGT0B    ,&
            &NFPGT1   ,NUMP    ,NG3D5    ,NSMAX
USE YOMCT0   , ONLY :  LALLOPR ,NPRINTLEV,LMESSP   ,LELAM      ,&
            &NCONF    ,NTASKS  ,LIOFOU1  ,LFPOS    ,NPRTRNS    ,&
            &NPRTRW   ,LMPDIAG ,LIOFOU15 ,LOUTPUT  ,NPRGPNS    ,&
            &LIODTND
USE YOMGEM   , ONLY :  NLOEN   ,NMEN     ,NDGLU    ,NMENG      ,&
            &NSTTYP   ,RSTRET
USE YOMSC2   , ONLY :  NSLBCT  ,NSTABUF  ,NLATPBF  ,NDIST  ,NDIEND,&
            &NCIST    ,NCIEND  ,NSLBR
USE YOMGT0B  , ONLY :  NSTAGT0B,NLENGT0B ,GT0BUF   ,NFLDSGT0   ,&
            &NFLDSGT1 ,NLTSGTB ,NLTSFTB  ,NPNTGTB0 ,NPNTGTB1   ,&
            &NLENGB   ,NSTAGT1B,NLENGT1B ,NLENGT0B1 ,NLENGT1B1 ,&
            &MSTABF
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
USE YOMGTNB  , ONLY : NLENGTNB ,NWFADT   ,NSTAGTNB
USE YOMLAP   , ONLY : MYMS
USE YOMVRTL  , ONLY : L801TL
USE YEMCT0   , ONLY : NECOAD   ,NECOTL
USE YOMNMIA  , ONLY : LNMIRQ   ,LNMIDB   ,LTIDCEP   ,NFILTM

#ifdef DOC

!**** *SUSC2A*  Initialize control of scan2 (calc in gridpoint space)

!     Purpose.
!     -------
!           Initialize YOMSC2, the common that controls the
!           multi - tasking and buffer usage in the grid - point
!           calculations under SCAN2MSM/DM.
!           Also prepare memory buffers.

!     Interface.
!     ---------
!        *CALL*  *SUSC2A*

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IU, IPROMAG, JL, IGL, IST1, IEN1, IGLSTA, &
            &IGLEND, IEN, ISP, IDWIDE, ISTA, IEND, JGL, &
            &IGLLEN, IPROMA, ISUMMEN, IFLDSGT0, IFLDSGT1, &
            &IFLDFPOS, IFLDS, IFLDS0, IFLDS1, J, JM, JROCA, &
            &IPLAT, ILAT, IPOS, JML, IM, IAUX0, IAUX1, I1, &
            &I2, I3, J1, IAUX,JJPCT

!     LOCAL LOGICAL SCALARS
LOGICAL ::   LLP 

INTERFACE
#include "trmtol.h"
END INTERFACE

REAL_B :: ZDUM(1)
REAL_B :: ZDUM1(1)

!    -------------------------------------------------------------------
!*     1. INITIALIZE YOMSC2.
!         -----------------

!*     1.1   CONTROL FOR SCAN2, START ADRESSES FOR ROWS IN BUFFERS ETC.

LLP = NPRINTLEV >= 1.OR. LALLOPR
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

IST1 = 1
IEN1 = NDGLL

IGLSTA = NDGSAL - 1
IGLEND = IGLSTA
IF (LMESSP) THEN
  IEN = NDGLL
ELSE
  IEN = NDGENG
ENDIF
ISP = IGLSTA

!    The definitions set in the following loop refer to fourier-space
!    ----------------------------------------------------------------

IDWIDE=NDGLG/2
IF (LMESSP) THEN
  ALLOCATE(NSLBCT (6,NDGSAL-IDWIDE:NDGLL+IDWIDE))
  ALLOCATE(NSTABUF(NDGSAL-IDWIDE:NDGLL+IDWIDE))
  ALLOCATE(NLATPBF(NDGSAL-IDWIDE:NDGLL+IDWIDE))
ELSE
  ALLOCATE(NSLBCT (6,NDGSAG:NDGENG))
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
  ISTA=NDGSAG
  IEND=NDGENG
ENDIF

DO JGL = ISTA,IEND
  IGL = JGL
  ISP = ISP + 1
  NSTABUF(ISP) = 1
  IF (LELAM .AND. ((NCONF == 401).OR.(NCONF == 501).OR.&
   &(NCONF == 601).OR.&
   &(NCONF == 801.AND..NOT.L801TL))&
   &.AND. (NECOTL == 0.AND.NECOAD == 0)) THEN
    NDIST  (ISP)=NSTABUF(ISP) + 1
    NDIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
  ELSE
    NDIST  (ISP)=NSTABUF(ISP) + MAX(1,NDLUNG)
    NDIEND (ISP)=NSTABUF(ISP) + MIN(NLOEN(ISP),NDLUXG)
  ENDIF
  NCIST  (ISP)=NSTABUF(ISP) + 1
  NCIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
  NLATPBF(ISP) = JGL
  IGLSTA = IGLEND + 1
  IGLEND = IGLSTA
  IGLLEN = NLOEN(IGLSTA) + 3
  211 CONTINUE
  IF (IGLEND+1  <=  IEN)THEN
    IF( LMESSP )THEN
      IPROMA = NPROMAG
    ELSE
!     * make smaller packets at the end to avoid out-of-balance
      IF (IEN-IGLEND <= MIN(2*NTASKS,NDGNH) .AND. NCONF == 1) THEN
        IPROMA = NPROMA/NTASKS
      ELSE
        IPROMA = NPROMA
      ENDIF
    ENDIF

    IF (IGLLEN + NLOEN(IGLEND+1) + 3  <=  IPROMA) THEN
      IGLEND = IGLEND + 1
      ISP = ISP + 1
      NSTABUF(ISP) = 1 + IGLLEN
      IF (LELAM .AND. ((NCONF == 401).OR.(NCONF == 501).OR.&
       &(NCONF == 601).OR.&
       &(NCONF == 801.AND..NOT.L801TL))&
       &.AND. (NECOTL == 0.AND.NECOAD == 0)) THEN
        NDIST  (ISP)=NSTABUF(ISP) + 1
        NDIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
      ELSE
        NDIST  (ISP)=NSTABUF(ISP) + MAX(1,NDLUNG)
        NDIEND (ISP)=NSTABUF(ISP) + MIN(NLOEN(ISP),NDLUXG)
      ENDIF
      NCIST  (ISP)=NSTABUF(ISP) + 1
      NCIEND (ISP)=NSTABUF(ISP) + NLOEN(ISP)
      NLATPBF(ISP) = JGL
      IGLLEN = IGLLEN + NLOEN(IGLEND) + 3
      GOTO 211
    ENDIF
  ENDIF

! *** FIRST AND LAST ROW OF PACKET ***

  IF(.NOT.LMESSP)THEN

    NSLBCT(1,JGL) = IGLSTA
    NSLBCT(2,JGL) = IGLEND

!   *** PACKET USED IN NON - LAGGED MODE OR NOT ***
    IF (IGLEND >= IST1.AND. IGLSTA <= IEN1) THEN
      NSLBCT(3,JGL) = 1
    ELSE
      NSLBCT(3,JGL) = 0
    ENDIF

!   *** PACKET USED IN LAGGED MODE OR NOT ***
    IF (IGLEND >= 1.AND. IGLSTA <= NDGLG) THEN
      NSLBCT(4,JGL) = 1
    ELSE
      NSLBCT(4,JGL) = 0
    ENDIF

  ENDIF

  IF (IGLEND == IEN) EXIT
ENDDO
NSLBR = IGL

!    -------------------------------------------------------------------
!*        2. INITIALIZE MEMORY BUFFERS.
!            -------------------------

!*        2.1   FOURIER

IF( .NOT.LMESSP )THEN

  IF (.NOT.LIOFOU1.AND. (NG3D0 /= 0.OR.NG3D1 /= 0)) THEN
    DO JGL = NDGSAG,NDGENG
      NSTAGT0B(JGL) = -999
    ENDDO
    ISUMMEN = 0
    IFLDSGT0 = NFLILT0
    IFLDSGT1 = NG3D1 * NFLEVG + NG2D1
    IFLDFPOS = MAX(NFPGT0B,NFPGT1)
    IFLDS =  MAX(IFLDSGT0,IFLDSGT1,IFLDFPOS)
    DO JGL = 1,NDGLG
      NSTAGT0B(JGL) = ISUMMEN * IFLDS
      ISUMMEN = ISUMMEN + 2 * (NMEN(JGL) + 1)
    ENDDO
    NLENGT0B = ISUMMEN * IFLDS
    ALLOCATE(GT0BUF(NLENGT0B))
    IF (LLP) WRITE(IU,9) 'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
  ENDIF

ELSE

  IF(.NOT.LIOFOU1.AND.(NG3D0 /= 0.OR.NG3D1 /= 0)) THEN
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
      IF (JROCA == MYSETW) THEN
        NLTSFTB(JROCA)=-9999
      ELSE
        IPLAT = 0
        DO J=1,NULTPP(JROCA)
          ILAT = NPTRLS(JROCA)+J-1
          DO JM=1,NUMP
            IF (ILAT  >  NDGNH-NDGLU(MYMS(JM)) .AND.&
             &ILAT  <=  NDGNH+NDGLU(MYMS(JM))) THEN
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
          IF (IM  <=  NMEN(JL)) THEN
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

  IF(.NOT.LIOFOU1.AND.NG3D1 /= 0) THEN
    DO JROCA=1,NPRTRW
      IPOS=0
      DO JL=1,NULTPP(JROCA)
        IGL = NPTRLS(JROCA) + JL - 1
        DO J=1,NUMP
          IM=MYMS(J)
          IF (IM  <=  NMENG(IGL)) THEN
            NPNTGTB1(J,IGL)=IPOS
            IPOS=IPOS+1
          ELSE
            NPNTGTB1(J,IGL)=-99
          ENDIF
        ENDDO
      ENDDO
    ENDDO
    IF (NPHASE  ==  1) THEN
      IAUX0=0
      IAUX1=0
      DO JROCA=1,NPRTRNS-1
        I1 = MYSENDSETA(JROCA)
        I2 = MYRECVSETA(JROCA)
        DO J=1,NPRTRNS-1
          IF(MYSENDSETA(J) == I2) I3 =MYRECVSETA(J)
        ENDDO
        IAUX0=MAX(NLTSFTB(I1),NLTSGTB(I2),IAUX0)
        IAUX1=MAX(NLTSGTB(I2),NLTSFTB(I3),IAUX1)
      ENDDO
      IAUX0=MAX(NLTSGTB(MYSETW),IAUX0)
      IAUX1=MAX(NLTSGTB(MYSETW),IAUX1)
    ELSE
      DO J=1,NPRTRNS
        DO J1=1,NPRTRNS
          NLENGB(J1,J) = 0
        ENDDO
      ENDDO
      DO JGL=1,NDGLG
        DO JM=0,NMENG(JGL)
          NLENGB(NPROCM(JM),NPROCL(JGL))=NLENGB(NPROCM(JM),NPROCL(JGL))+1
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
  IF (.NOT.LIOFOU15.AND.NG3D5 /= 0) THEN
    NSTAGT5B(:) = NSTAGT0B(:)
  ENDIF
  NLENGT5B = NLENGT0B
!cli fix

! * call trmtol with 0 fields to transpose, to initialise mstabf

  CALL TRMTOL(ZDUM1,ZDUM,1,NLTSGTB,NLTSFTB,NSTAGT0B,0)

  IF (LOUTPUT) THEN
    WRITE(NULOUT,'('' OUTPUT FROM ROUTINE SUSC2A '')')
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
      DO JGL=1,NDGLG
        WRITE(NULOUT,'(10I8)') NPNTGTB1(1:NUMP,JGL)
      ENDDO
      IF (NPHASE /= 1) THEN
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

  IF(.NOT.LIOFOU15.AND.NG3D5 /= 0) THEN
    ALLOCATE(GT5BUF(NLENGT5B))
    IF (LLP) WRITE(IU,9)'GT5BUF   ',SIZE(GT5BUF),SHAPE(GT5BUF)
  ENDIF
ENDIF


!*        3.5   ACCUMULATION OF DIABATIC TENDENCIES (actual all. in suall

! NFILTM, NFILTN ARE DEFINED IN HOUGH SPACE, ON THE REAL SPHERE
IF (NSTTYP == 1) THEN
  NWFADT = NFILTM + 1
ELSE
  NWFADT = RSTRET * (NXMAX + 1) + 1
  NWFADT = MIN(NWFADT,NSMAX)
ENDIF

IF (.NOT.LIODTND  .AND.  LNMIRQ .AND. LNMIDB .AND. LTIDCEP) THEN
  DO JGL = NDGSAG,NDGENG
    NSTAGTNB(JGL) = -999
  ENDDO
  ISUMMEN = 0
  DO JJPCT = NDGSAG,NSLBR
    NSTAGTNB(JJPCT) = ISUMMEN

!   DO JGL = NSLBCT(1,JJPCT),NSLBCT(2,JJPCT)

    DO JGL = IGLSTA,IGLEND
      ISUMMEN = ISUMMEN + (3*NFLEVG+1)*2*MIN(NWFADT,NMEN(JGL))
    ENDDO
  ENDDO
  NLENGTNB = ISUMMEN

ELSE
  NLENGTNB = 1
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!    ------------------------------------------------------------------

END SUBROUTINE SUSC2A
