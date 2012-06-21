SUBROUTINE CPGLAG(KCURRENT_ITER,LDFULLIMP,LDNHDYN,CDCONF,&
 &KNUMB,KSTGLO,KNUMBE,&
 &PB2,PB2AUX,PGM,&
 &PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PSPD1,&
 &PSVD1,PSVDAUX1,PSVT1,PSPT1,&
 &PAT1,PVVELPP,PTPP)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   
USE YOMCT0   , ONLY : LSLAG    ,LPC_OLD   ,LPC_NOTR, LPC_FULL
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NSITER   ,TSTEP    ,TDT      
USE YOMNMIA  , ONLY : NACUMTS  ,NACUMTF  ,RTACUMT  ,LACUMTND
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMTEND  , ONLY : GTENDU   ,GTENDV   ,GTENDT   ,GTNDPS 
USE YOMAUX   , ONLY : MSLB2VDAUX1, NFLDSLB2AUX
USE YOMGEM   , ONLY : RSTRET   ,NSTTYP
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2PD1 ,&
            &MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,MSLB2U0  ,&
            &MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,&
            &MSLB2USI ,MSLB2VSI ,MSLB2TSI ,&
            &MSLB2PDSI,MSLB2VDSI,MSLB2SPSI,MSLB2VVEL ,&
            &MSLB2PCU1, MSLB2PCV1, MSLB2PCT1 ,&
            &MSLB2PCPD1, MSLB2PCVD1, MSLB2PCSP1

#ifdef DOC
!**** *CPGLAG* - Grid point calculations - lagged part.

!     Purpose.
!     --------
!           Grid point calculations lagged part.

!**   Interface.
!     ----------
!        *CALL* *CPGLAG*

!        Explicit arguments :
!        --------------------
!
!        --- KCURRENT_ITER,LDFULLIMP,LDNHDYN : missing some comments ---
!        CDCONF    : configuration of work
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        --- KNUMBE : missing some comments ---
!        PB2       : "SLB2" second buffer.
!        PB2AUX    : auxiliary "SLB2" buffer.
!        PGM       : mapping factor.
!        PUT1      : u at time t+dt
!        PVT1      : v at time t+dt
!        PTT1      : T at time t+dt
!        PQT1      : q at time t+dt
!        PO3T1     : ozone mixing ratio at time t+dt
!        PLT1      : ql at time t+dt
!        PIT1      : qi at time t+dt
!        PSPD1     : pressure departure at time t+dt
!        PSVD1     : vertical divergence at time t+dt
!        PSVDAUX1  : auxiliary vertical divergence at time t+dt
!        PSVT1     : passive scalar var at time t+dt
!        PSPT1     : surface pressure variable at time t+dt
!        PAT1      : cloud fraction at time t+dt
!        PVVELPP   : vertical velocity
!        PTPP      : T for model-level post-processing (needed in case
!                                                    of spectral RT)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-02-01
!      D. Giard : 92-05-22  adaptation of NNMI to semi-lag. scheme
!      D.Dent   : 92-06-25  Remove event logic
!      D. Giard : 92-10-30  CDCONF='M' for total tendencies (NNMI)
!      D. Giard : 92-11-26  accumulation of diab. tend. for lagged physics
!      D. Giard : 92-12-23  correction of CDCONF='M' (time-step)
!      K. Yessad: 18/12/1992. Non interpolating vertical semi-lag scheme.
!      M. Hamrud: 93-02-15 "post-physics" moved to POSTPHY
!      D. Giard : 93-04-08  time-step for dynamical tendencies
!      D. Giard : 93-05-17  LLADNMI
!      D. Giard : 93-05-24  ACUMTND2 --> CPACTND2
!      M. Deque : 93-05-27 subgrid surface temperature and fluxes
!      M. Hamrud/P. Viterbo :93-10-05 New ECMFW surface scheme
!      Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!      Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!      M.Hamrud : 94-01-31 Memory savings (pass some local arrays to
!                          LAPINE for use as work space)
!      Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!      M. Deque : 94-09-05 Aerosols and thermal roughness
!      C. Temperton: 94-05-12 : Spectral RT option
!      Modified 94-06-20 by M.Hamrud : upper air grid-point file
!      Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!      Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!      Modified 95-01-18 by M.Hamrud (cleaning and splitting)
!      Modified 95-02-06 by C. Temperton: two-time-level scheme
!      Modified 95-06-06 by D. Giard : time-step for semi-lag. tendencies
!      Modified 95-10-18 by J.F. Mahfouf : storage of the trajectory t-dt
!      Modified 95-08-25 by T. Stockdale: accumulation of fluxes for coupling
!      Modified OCT 1995 by K. YESSAD:
!        - Update dummy arguments of LAPINE for accurate 2TL SL scheme.
!      Modified 96-02-20 by MPP Group  : Adapted for Message Passing
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 96-06-01 by M. Janousek and R. Bubnova: SL non-hydrostatic
!      Modified 96-05-29 by D. Giard : CDCONF='X' for initial fluxes
!      Modified 97-05-29 by M. Deque : Frozen FMR                   
!      Modified 97-06-13 by J. Bidlot : add wave specific fields
!      Modified 98-01-08 by E. Holm : Included ozone in Eulerian model
!      Modified 98-05-27 by E. Holm : Reorder ozone in calls to LAPINE and CALLPAR
!      Modified 98-07-31 by K. YESSAD: cleaning
!      Modified 98-09-01 by N. Wedi: split physics in semi-lagrangian mode
!      Modified 98-10-21 by Z. Bencetic Klaic: control on NTOZ1D
!        - removal of options requiring an anterior point in the 2TLSL
!      Modified 98-12-04 by K. YESSAD: option 'lradvtoro'.
!      Modified 99-03-26 by J. Teixeira: Surface tiling
!      Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!      Modified 99-09-21 by D.SALMOND : 'On demand' Semi-Lagrangian Comms
!      Modified 00-02-11 by C. Temperton: added KVSEP
!      Modified 00-03-06 by A.Beljaars: PP of TTRC,TSRC,STRC,SSRC,ES,SMLT,10FG,LSFP
!      Modified 00-05-15 by C.Jakob: New surface DDH
!      Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!      Modified 00-10-03 by C.Fischer: interface of PB2 in NHS iter step
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Modified 01-08-07 by R. El Khatib - Pruning options
!      03-2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!      Modified 02-09-30 by P. Smolikova - variable d4 in NH
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

! * DUMMY:
INTEGER_M :: KCURRENT_ITER
LOGICAL LDFULLIMP
LOGICAL LDNHDYN
CHARACTER*1 CDCONF
INTEGER_M :: KNUMB
INTEGER_M :: KSTGLO
INTEGER_M :: KNUMBE
REAL_B :: PB2  (NPROMA,NFLDSLB2)
REAL_B :: PB2AUX(NPROMA,NFLDSLB2AUX)
REAL_B :: PGM  (NPROMA)
REAL_B :: PUT1 (NPROMA,NFLEVG)
REAL_B :: PVT1 (NPROMA,NFLEVG)
REAL_B :: PTT1 (NPROMA,NFLEVG)
REAL_B :: PQT1 (NPROMA,NFLEVG)
REAL_B :: PO3T1(NPROMA,NFLEVG)
REAL_B :: PLT1 (NPROMA,NFLEVG)
REAL_B :: PIT1 (NPROMA,NFLEVG)
REAL_B :: PSPD1(NPROMA,NFLEVG)
REAL_B :: PSVD1(NPROMA,NFLEVG)
REAL_B :: PSVDAUX1(NPROMA,NFLEVG)
REAL_B :: PSVT1(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT1(NPROMA)
REAL_B :: PAT1 (NPROMA,NFLEVG)
REAL_B :: PVVELPP(NPROMA,NFLEVG)
REAL_B :: PTPP (NPROMA,NFLEVG)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IEND, IENDC, ILEV, IPCT, IST, ISTC, JLEV, JROF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLADNMI, LLMLPP, LLNHSFIRST, LLNHSITER, LLNOTR, LLPC_FULL_C

! * LOCAL REAL SCALARS:
REAL_B :: ZDT, ZNORM

!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

IPCT = 1

! corrector of full iterative process 
LLPC_FULL_C=LPC_FULL.AND.CDCONF == 'S'
LLNOTR = (LDNHDYN.AND.LPC_OLD).OR.LPC_NOTR
! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LLNOTR.AND.(.NOT.LDFULLIMP).AND.NSITER > 0.AND.KCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(KCURRENT_ITER >= 1).AND.(.NOT.LDFULLIMP).AND.&
 &LLNOTR.AND.(CDCONF == 'S')

! Adiabatic NNMI iteration
LLADNMI = CDCONF == 'E' .OR. CDCONF == 'F'
! NNMI iteration or initial fluxes
! Time-step for tendencies (dyn.:TSTEP (eul) or RTACUMT (slag), total:RTACUMT)
IF (LLADNMI) THEN
  IF (LSLAG) THEN
    ZDT = RTACUMT
  ELSE
    ZDT = TSTEP
  ENDIF
ELSEIF (CDCONF == 'M') THEN
  ZDT = RTACUMT
ELSE
  ZDT= TDT
ENDIF

IF(CDCONF == 'B') THEN
  LLMLPP = .TRUE.
ELSE
  LLMLPP = .FALSE.
ENDIF

IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMBE

!     ------------------------------------------------------------------

!*       5.   FINISH
!             ------

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)

IF(LLNHSITER) THEN

  IF( LPC_OLD.AND.LDNHDYN)THEN

    DO JLEV=1,NFLEVG
      ILEV = JLEV-1
      DO JROF=IST,IEND
        PSPD1(JROF,JLEV) = PB2(JROF,MSLB2PD1+ILEV)
      ENDDO
    ENDDO

  ELSEIF( LPC_NOTR )THEN

    DO JLEV=1,NFLEVG
     ILEV = JLEV-1
     DO JROF=IST,IEND
       PUT1(JROF,JLEV)  = PB2(JROF,MSLB2U1+ILEV)
       PVT1(JROF,JLEV)  = PB2(JROF,MSLB2V1+ILEV)
       PTT1(JROF,JLEV)  = PB2(JROF,MSLB2T1+ILEV)
     ENDDO
    ENDDO

    IF( LDNHDYN )THEN
      DO JLEV=1,NFLEVG
        ILEV = JLEV-1
        DO JROF=IST,IEND
          PSPD1(JROF,JLEV) = PB2(JROF,MSLB2PD1+ILEV)
          PSVD1(JROF,JLEV) = PB2(JROF,MSLB2VD1+ILEV)
        ENDDO
      ENDDO
    ENDIF
  
    DO JROF=IST,IEND
      PSPT1(JROF) = PB2(JROF,MSLB2SP1)
    ENDDO 

  ENDIF


ELSE

  CALL GPENDTR(CDCONF,LDFULLIMP &
   &,IST,IEND,LLADNMI,LLMLPP,ZDT &
   &,PB2(1,MSLB2U1)  ,PB2(1,MSLB2V1)  ,PB2(1,MSLB2T1)&
   &,PB2(1,MSLB2Q1)  ,PB2(1,MSLB2O31) ,PB2(1,MSLB2L1)&
   &,PB2(1,MSLB2I1)  ,PB2(1,MSLB2A1)&
   &,PB2(1,MSLB2PD1) ,PB2(1,MSLB2VD1) ,PB2AUX(1,MSLB2VDAUX1)&
   &,PB2(1,MSLB2SV1) ,PB2(1,MSLB2SP1)&
   &,PB2(1,MSLB2U0)  ,PB2(1,MSLB2V0)  ,PB2(1,MSLB2T0)&
   &,PB2(1,MSLB2SP0) ,PB2(1,MSLB2VVEL)&
   &,PB2(1,MSLB2USI) ,PB2(1,MSLB2VSI) ,PB2(1,MSLB2TSI)&
   &,PB2(1,MSLB2SPSI),PB2(1,MSLB2PDSI),PB2(1,MSLB2VDSI)&
   &,PUT1    ,PVT1     ,PTT1    ,PQT1   ,PO3T1  ,PLT1   ,PIT1  ,PAT1 &
   &,PSPD1   ,PSVD1    ,PSVDAUX1,PSVT1   ,PSPT1  ,PVVELPP,PTPP)

ENDIF

!*       5.2   WRITE OUT NON-HYDROSTATIC STRANGER Y

IF (LLNHSFIRST.AND.LSLAG) THEN
  CALL ESTRCPL(IST,IEND,ISTC,IENDC,KSTGLO,IPCT,PB2(1,MSLB2Y1) &
    &, PB2(1,MSLB2PCU1),PB2(1,MSLB2PCV1),PB2(1,MSLB2PCT1) &
    &, PB2(1,MSLB2PCPD1),PB2(1,MSLB2PCVD1),PB2(1,MSLB2PCSP1) )
ENDIF


!*       5.5  LAST STEP IN ACCUMULATION OF DIABATIC TENDENCIES

IF (LACUMTND.AND.NSTEP == NACUMTF-1.AND..NOT.LLNHSITER.AND..NOT.LLPC_FULL_C) THEN
  ZNORM = _ONE_ / REAL(NACUMTF - NACUMTS + 1,JPRB)
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PTT1(JROF,JLEV) = GTENDT(JROF+KSTGLO-1,JLEV) * ZNORM
      PUT1(JROF,JLEV) = GTENDU(JROF+KSTGLO-1,JLEV) * ZNORM
      PVT1(JROF,JLEV) = GTENDV(JROF+KSTGLO-1,JLEV) * ZNORM
    ENDDO
  ENDDO

  DO JROF=IST,IEND
    PSPT1(JROF) = GTNDPS(JROF+KSTGLO-1) * ZNORM
  ENDDO
!     ------------------------------------------------------------------

!*       5.54  SET Q ARRAY TO 0.
!              -----------------

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PQT1(JROF,JLEV) = _ZERO_
    ENDDO
  ENDDO
ENDIF

!*       5.6  DIVIDE BY MAP FACTOR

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
END SUBROUTINE CPGLAG
