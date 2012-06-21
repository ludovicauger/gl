SUBROUTINE CPGLAGTL (CDCONF,KNUMB,KSTGLO,KNUMBE,&
 &KASLB1,KSLB2,PB2,&
 &PGM,&
 &PUT1,PVT1,PTT1,PQT1,PO3T1,PSVT1,PSPT1,PSPD1,PSVD1,&
 &PFORCEU,PFORCEV,PFORCET,PFORCEQ)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,&
            &NFLEVG   ,NFPASS   ,NPROMA   ,LGPO3    ,LSPO3
USE YOMCT0   , ONLY : NSTART   ,LSLAG    ,LNHDYN
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TDT      ,NSITER   ,NCURRENT_ITER
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,RSTRET,&
            &NSTTYP
USE YOMRIP   , ONLY : RIP0     ,RCODEC   ,RSIDEC   ,RCOVSR   ,RSIVSR
USE YOMIOP   , ONLY : NG3D95   ,NG3P95   ,NG3S95   ,NG2T95   ,NG2D95
USE YOMSC2   , ONLY : NSLB1    ,NSLB2    ,NFLDSLB2 ,&
            &NFLDSLB1
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHY2  , ONLY : TSPHY
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOERIP   , ONLY : RCODECM  ,RSIDECM  ,RCOVSRM  ,RSIVSRM
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVXP     ,&
            &NVXP2    ,NCSS    ,NTILES   ,NCXP     ,NVRADF   ,&
            &NVEXTR   ,NVXTR2  ,NCEXTR
USE YOPHNC   , ONLY : LETRAJP
USE PTRSLB1  , ONLY:   MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,&
            &MSLB1VR9 ,MSLB1SP0 ,MSLB1SP9 ,MSLB1U9  ,MSLB1V9  ,&
            &MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,&
            &MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1QP9 ,MSLB1O3P9,&
            &MSLB1SV9 ,MSLB1C9  ,&
            &MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,MSLB1C0  ,&
            &MSLB1UR05,MSLB1VR05,MSLB1WR05,MSLB1UR95,MSLB1VR95,&
            &MSLB1SP05,MSLB1SP95,MSLB1U95 ,MSLB1V95 ,MSLB1T95 ,&
            &MSLB1Q95 ,MSLB1O395,MSLB1C95 ,MSLB1U05 ,MSLB1V05 ,&
            &MSLB1T05 ,MSLB1C05 
USE PTRSLB2  , ONLY :  MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2SV1 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,&
            &MSLB2PD1 ,MSLB2VD1 ,&
            &MSLB2SP1 ,MSLB2U9  ,MSLB2V9  ,MSLB2T9  ,MSLB2Q9  ,&
            &MSLB2O39 ,MSLB2L9  ,MSLB2A9  ,MSLB2I9  ,MSLB2SP9 ,&
            &MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,MSLB2VVEL,&
            &MSLB2URL ,MSLB2VRL ,MSLB2WRL ,&
            &MSLB2URL5,MSLB2VRL5,MSLB2WRL5,&
            &MSLB2U15 ,MSLB2V15 ,MSLB2PDSI,MSLB2VDSI
USE PTRGP0   , ONLY : MGP0
USE PTRGP9   , ONLY : MGP9     ,MTSLNU9  ,MQLINU9  ,MFSNNU9  ,&
            &MTRENU9  ,MWRENU9
USE PTRGPD   , ONLY : MVNACPR  ,MVDIEWSS ,MVDINSSS ,&
            &MVDISSHF ,MVDIE    ,MVDZ0F   ,MVDLZ0H ,&
            &MVDEWSSTL,MVDNSSSTL,MVDSSHFTL,MVDETL   ,MVDSKTTL
USE TRAJ_CONST, ONLY: MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFGETRL5,&
            &MVFITM5  ,MVFVEG5  ,MVFVRLAN5,MVFVRLDI5,MVFSIG5  ,&
            &MVFLZ0H5 ,&
            &MVFCVL5  ,MVFCVH5 ,MVFTVL5 ,MVFTVH5 ,MVFCI5  ,&
            &MVFSST5, NTRAJ_CST
USE PTRGP5   , ONLY : MASNU5  ,MRSNU5 , MTSNU5

#ifdef DOC
!**** *CPGLAGTL* - Grid point calculations lagged part.Tan. linear.

!     Purpose.
!     --------
!           Grid point calculations lagged part.TL

!**   Interface.
!     ----------
!        *CALL* *CPGLAGTL(...)*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : Global offset for surface fields
!        KNUMBE    : number of elements of arrays for which buffer write/read
!                    are performed (used in message passing version)
!        KASLB1    : first dimension of SL1 buffer
!        PGM       : map factor      (input)
!        PUT1      : u at time t+dt
!        PVT1      : v at time t+dt
!        PTT1      : T at time t+dt
!        PQT1      : Q at time t+dt
!        PO3T1     : ozone at time t+dt
!        PSVT1     : passiv scalar var at time t+dt
!        PSPT1     : surface pressure variable at time t+dt
!        PSPD1     : pressure departure in nh at time t+dt
!        PSVD1     : pseudo vertical divergence in nh at time t+dt

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL_TL.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-08
!      L.Isaksen: 96-02-02 Message Passing option added
!      J.F. Mahfouf: 97-02-24 Call to E.C.M.W.F. linear physics
!      E.Holm   : 98-01-14 Ozone included
!      M. Charron   : 98-09-22 NH variables
!      C. Fischer: 00-02-04 add dummy KNUMBE
!      C.Temperton: 99-07-19 Tangent-linear of semi-Lagrangian scheme
!      Y.Tremolet: 00-08-15 use module TRAJECTORY
!      C.Fischer: 00-11-14 interface of PB2 in NHS iter step
!      R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNUMB
INTEGER_M :: KNUMBE
INTEGER_M :: KSLB2
INTEGER_M :: KSTGLO
INTEGER_M :: KASLB1




CHARACTER*1 CDCONF
REAL_B :: PB2  (NPROMA,NFLDSLB2)
REAL_B :: PGM    (NPROMA)
REAL_B :: PUT1 (NPROMA,NFLEVG)
REAL_B :: PVT1 (NPROMA,NFLEVG)
REAL_B :: PTT1 (NPROMA,NFLEVG)
REAL_B :: PQT1 (NPROMA,NFLEVG)
REAL_B :: PO3T1(NPROMA,NFLEVG)
REAL_B :: PSVT1(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT1(NPROMA)
REAL_B :: PSPD1(NPROMA,NFLEVG)
REAL_B :: PSVD1(NPROMA,NFLEVG)
REAL_B :: PFORCEU(NPROMA,NFLEVG)
REAL_B :: PFORCEV(NPROMA,NFLEVG)
REAL_B :: PFORCET(NPROMA,NFLEVG)
REAL_B :: PFORCEQ(NPROMA,NFLEVG)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, IFIELDS, IFLD9,&
             &IGLEN, IGLST, ILEV, IPCT, IPCTR, &
             &IST, ISTC, JFLD, JGL, JLEV, JROF, &
             &JVAR, IFLDTL, IFLDN, IFLDX, IBLK

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLPHYL, LLNHSFIRST, LLNHSITER,&
           &LLFULLIMP

!     LOCAL REAL SCALARS
REAL_B :: ZALPH5, ZDTPHY
 
!     MORE LOCAL REAL SCALARS
!!! N.B. If LSLPHY=.T. is included in the tangent-linear
!        code, these will have to be made into arrays:
REAL_B :: ZUP9,ZVP9,ZTP9,ZQP9,ZLP9,ZIP9,ZAP9,ZO3P9


!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

IPCT = 1
IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMBE


LLFULLIMP=.FALSE.

! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LNHDYN.AND.(.NOT.LLFULLIMP).AND.NSITER > 0.AND.NCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LLFULLIMP).AND.&
 &(LNHDYN).AND.(CDCONF == 'S')


!*       1.5  DYNAMICS (provisional ?) for non-hydrostatic iteration

IF(LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PSPD1(JROF,JLEV) = PB2(JROF,MSLB2PD1+ILEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       5.   FINISH
!             ------

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)

IF (.NOT.LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PUT1(JROF,JLEV)=PB2(JROF,MSLB2U1+ILEV)+PB2(JROF,MSLB2USI+ILEV)
      PVT1(JROF,JLEV)=PB2(JROF,MSLB2V1+ILEV)+PB2(JROF,MSLB2VSI+ILEV)
      PTT1(JROF,JLEV)=PB2(JROF,MSLB2T1+ILEV)+PB2(JROF,MSLB2TSI+ILEV)
      PQT1(JROF,JLEV)=PB2(JROF,MSLB2Q1+ILEV)
      IF (LGPO3.OR.LSPO3) THEN
        PO3T1(JROF,JLEV)=PB2(JROF,MSLB2O31+ILEV)
      ENDIF
      IF(LNHDYN) THEN
        PSPD1(JROF,JLEV)=PB2(JROF,MSLB2PD1+ILEV)+&
         &PB2(JROF,MSLB2PDSI+ILEV)
        PSVD1(JROF,JLEV)=PB2(JROF,MSLB2VD1+ILEV)+&
         &PB2(JROF,MSLB2VDSI+ILEV)
      ENDIF
    ENDDO
  ENDDO
  DO JROF=IST,IEND
    PSPT1(JROF)=PB2(JROF,MSLB2SP1)+PB2(JROF,MSLB2SPSI)
  ENDDO
  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      ILEV = NFLEVG*(JVAR-1)+JLEV-1
      DO JROF=IST,IEND
        PSVT1(JROF,JLEV,JVAR)=PB2(JROF,MSLB2SV1+ILEV)
      ENDDO
    ENDDO
  ENDDO

ENDIF

!*       5.5  DIVIDE BY MAP FACTOR

IF(.NOT.(ABS(RSTRET-_ONE_) < EPSILON(_ONE_)*100._JPRB .AND. NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PUT1(JROF,JLEV) = PUT1(JROF,JLEV)/PGM(JROF)
      PVT1(JROF,JLEV) = PVT1(JROF,JLEV)/PGM(JROF)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPGLAGTL
