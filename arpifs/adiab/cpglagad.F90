SUBROUTINE CPGLAGAD (CDCONF,KNUMB,KSTGLO,KNUMBE,KSLB2,PB2,&
 &PGM,&
 &PUT1,PVT1,PTT1,PQT1,PO3T1,PSVT1,&
 &PSPT1,PSPD1,PSVD1)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,&
            &NFLEVG   ,NFPASS   ,NPROMA   ,LGPO3    ,LSPO3
USE YOMCT0   , ONLY : NSTART   ,LSLAG    ,LNHDYN
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TDT      ,NSITER   ,NCURRENT_ITER
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,RSTRET,&
            &NSTTYP
USE YOMRIP   , ONLY : RIP0     ,RCODEC   ,RSIDEC   ,RCOVSR   ,RSIVSR
USE YOMIOP   , ONLY : NG3D95   ,NG3P95   ,NG3S95   ,NG2T95   ,NG2D95
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHY2  , ONLY : TSPHY
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOERIP   , ONLY : RCODECM  ,RSIDECM  ,RCOVSRM  ,RSIVSRM
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVXP     ,&
            &NVXP2    ,NCSS    ,NTILES   ,NCXP     ,NVRADF   ,&
            &NVEXTR   ,NVXTR2  ,NCEXTR
USE YOPHNC   , ONLY : LETRAJP
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2SV1 ,&
            &MSLB2PD1 ,MSLB2VD1 ,&
            &MSLB2SP1 ,MSLB2U9  ,MSLB2V9  ,MSLB2T9  ,MSLB2Q9  ,&
            &MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,MSLB2A9  ,MSLB2SP9 ,&
            &MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,MSLB2VVEL,&
            &MSLB2URL ,MSLB2VRL ,MSLB2WRL ,MSLB2URL5,MSLB2VRL5,&
            &MSLB2WRL5,MSLB2U15 ,MSLB2V15 ,MSLB2PDSI,MSLB2VDSI
USE PTRGP0   , ONLY : MGP0
USE PTRGP9   , ONLY : MGP9     ,MTSLNU9  ,MQLINU9  ,MFSNNU9  ,&
            &MTRENU9  ,MWRENU9
USE PTRGP1   , ONLY : MTRENU1
USE PTRGPD   , ONLY : MVNACPR  ,MVDIEWSS ,MVDINSSS ,&
            &MVDISSHF ,MVDIE    ,MVDZ0F   ,MVDLZ0H ,&
            &MVDEWSSTL,MVDNSSSTL,MVDSSHFTL,MVDETL   ,MVDSKTTL
USE TRAJ_CONST, ONLY : MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFGETRL5,&
            &MVFITM5  ,MVFVEG5  ,MVFVRLAN5,MVFVRLDI5,MVFSIG5  ,&
            &MVFLZ0H5 ,&
            &MVFCVL5  ,MVFCVH5 ,MVFTVL5 ,MVFTVH5 ,MVFCI5  ,&
            &MVFSST5, NTRAJ_CST
USE PTRGP5   , ONLY : MASNU5  ,MRSNU5 , MTSNU5
USE TRAJECTORY, ONLY: get_traj_sfc, get_traj_phys, NGP5

#ifdef DOC
!**** *CPGLAGAD* - Grid point calculations lagged part.adjoint.

!     Purpose.
!     --------
!           Grid point calculations lagged part.AD

!**   Interface.
!     ----------
!        *CALL* *CPGLAGAD(...)*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : Global offset for surface fields
!        KNUMBE    : number of elements of arrays for which buffer write/read
!                    are performed (used in message passing version)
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
!        Called by GP_MODEL_AD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-08
!      L.Isaksen: 96-02-20 Message Passing option added
!      J.F. Mahfouf: 97-02-24 Call to E.C.M.W.F. linear physics
!      E.Holm   : 98-01-14 Ozone included
!      C.Temperton: 99-10-19 Adjoint of semi-Lagrangian
!      M.Charron: 98-11-24 Nonhydrostatic dynamics
!      C. Fischer: 00-02-04 add dummy KNUMBE
!      Y.Tremolet: 00-08-15 use module TRAJECTORY
!      G. Mozdzynski: 00-07-06 take out lapinead for reproducibility
!      C.Fischer: 00-11-14 interface of PB2 in NHS iter step
!      R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNUMB
INTEGER_M :: KNUMBE
INTEGER_M :: KSTGLO
INTEGER_M :: KSLB2




CHARACTER*1 CDCONF
REAL_B :: PB2  (NPROMA,NFLDSLB2)
REAL_B :: PGM  (NPROMA)
REAL_B :: PUT1 (NPROMA,NFLEVG)
REAL_B :: PVT1 (NPROMA,NFLEVG)
REAL_B :: PTT1 (NPROMA,NFLEVG)
REAL_B :: PQT1 (NPROMA,NFLEVG)
REAL_B :: PO3T1(NPROMA,NFLEVG)
REAL_B :: PSVT1(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT1(NPROMA)
REAL_B :: PSPD1(NPROMA,NFLEVG)
REAL_B :: PSVD1(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, IFIELDS, IGLEN, IGLST,&
             &IFLDN, IFLDX, IPCTR, &
             &ILEV, IPCT, IST, ISTC, &
             &IUSE, JGL, JLEV, JROF, JVAR, IBLK

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEWB, LLPHYL, LLNHSFIRST, LLNHSITER,&
           &LLFULLIMP

!     LOCAL REAL SCALARS
REAL_B :: ZALPH5, ZDTPHY


!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMBE

LLFULLIMP = .FALSE.

! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LNHDYN.AND.(.NOT.LLFULLIMP).AND.NSITER > 0.AND.NCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LLFULLIMP).AND.&
 &(LNHDYN).AND.(CDCONF == 'S')


!------------------------------------------------------------------------

!*       5.5  DIVIDE BY MAP FACTOR

IF(.NOT.(ABS(RSTRET-_ONE_) < EPSILON(_ONE_)*100._JPRB .AND. NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PUT1(JROF,JLEV) = PUT1(JROF,JLEV)/PGM(JROF)
      PVT1(JROF,JLEV) = PVT1(JROF,JLEV)/PGM(JROF)
    ENDDO
  ENDDO
ENDIF

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS

IF (.NOT.LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PB2(JROF,MSLB2U1+ILEV) = PB2(JROF,MSLB2U1+ILEV)+PUT1(JROF,JLEV)
      PB2(JROF,MSLB2V1+ILEV) = PB2(JROF,MSLB2V1+ILEV)+PVT1(JROF,JLEV)
      PB2(JROF,MSLB2T1+ILEV) = PB2(JROF,MSLB2T1+ILEV)+PTT1(JROF,JLEV)
      PB2(JROF,MSLB2Q1+ILEV) = PB2(JROF,MSLB2Q1+ILEV)+PQT1(JROF,JLEV)
      IF (LGPO3.OR.LSPO3) THEN
        PB2(JROF,MSLB2O31+ILEV) = PB2(JROF,MSLB2O31+ILEV)+PO3T1(JROF,JLEV)
      ENDIF
      IF(LNHDYN) THEN
        PB2(JROF,MSLB2PD1+ILEV) = PB2(JROF,MSLB2PD1+ILEV) +PSPD1(JROF,JLEV)
        PB2(JROF,MSLB2PDSI+ILEV)= PB2(JROF,MSLB2PDSI+ILEV)+PSPD1(JROF,JLEV)
        PB2(JROF,MSLB2VD1+ILEV) = PB2(JROF,MSLB2VD1+ILEV) +PSVD1(JROF,JLEV)
        PB2(JROF,MSLB2VDSI+ILEV)= PB2(JROF,MSLB2VDSI+ILEV)+PSVD1(JROF,JLEV)
      ENDIF
      PB2(JROF,MSLB2USI+ILEV) = PB2(JROF,MSLB2USI+ILEV)+PUT1(JROF,JLEV)
      PB2(JROF,MSLB2VSI+ILEV) = PB2(JROF,MSLB2VSI+ILEV)+PVT1(JROF,JLEV)
      PB2(JROF,MSLB2TSI+ILEV) = PB2(JROF,MSLB2TSI+ILEV)+PTT1(JROF,JLEV)
    ENDDO
  ENDDO
  DO JROF=IST,IEND
    PB2(JROF,MSLB2SP1)  = PB2(JROF,MSLB2SP1) +PSPT1(JROF)
    PB2(JROF,MSLB2SPSI) = PB2(JROF,MSLB2SPSI)+PSPT1(JROF)
  ENDDO
  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      ILEV = NFLEVG*(JVAR-1)+JLEV-1
      DO JROF=IST,IEND
        PB2(JROF,MSLB2SV1+ILEV) = PB2(JROF,MSLB2SV1+ILEV)+&
         &PSVT1(JROF,JLEV,JVAR)
      ENDDO
    ENDDO
  ENDDO

ENDIF


!*       1.5  DYNAMICS (provisional ?) for non-hydrostatic iteration

IF(LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PB2(JROF,MSLB2PD1+ILEV) = PB2(JROF,MSLB2PD1+ILEV)+PSPD1(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPGLAGAD
