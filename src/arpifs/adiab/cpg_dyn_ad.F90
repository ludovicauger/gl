#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DYN_AD( &
 ! --- INPUT IN TL ----------------------------------------------------
 & CDCONF, &
 & KST,KEND, &
 & LDLADNMI, &
 & PDT, &
 & PGM,PRCORI,PGOMVRL,PGOMVRM,PRATATX,PRATATH, &
 & POROG,POROGL,POROGM, &
 & PRE0,PDELP0,PRDELP0,PLNPR0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PCP0,PR0, &
 & PKAP0,PEVEL0,PVVEL0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM, &
 & PGFL,&
 ! --- INPUT/OUTPUT IN TL ---------------------------------------------
 & PGMV,PGMVS,&
 & PGPPC,PB1,PB2,PGMVT1,PGMVT1S,PGFLT1, &
 ! --- TRAJECTORY-INPUT -----------------------------------------------
 & PRE5,PDELP5,PRDELP5,PLNPR5, &
 & PLHU5,PLHV5, &
 & PHI5,PHIF5, &
 & PCP5,PR5,PKAP5, &
 & PEVEL5,PVVEL5,PSDVBC5, &
 & PSD_VF5,PGPPC5,&
 ! --- TRAJECTORY-INOUT -----------------------------------------------
 & PGMV5,PGMV5S,PGFL5, &
 ! --- INPUT-TEST -----------------------------------------------------
 & CDLOCK)

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NFLSA    ,NFLEVG   ,NPROMA   ,NPROMNH  ,NFGPPC  
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LPC_OLD  ,LPC_FULL 
USE YOMDYN   , ONLY : NCURRENT_ITER  
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1
USE YOPHLC   , ONLY : LSPHLC
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT9,YT5,YT1
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE PTRSLB1  , ONLY : MSLB1SP9 ,MSLB1C0 
USE PTRGPPC  , ONLY : &
 & MGPPCO_Y  ,MGPPCO_GL ,MGPPCO_GM ,MGPPCO_RR ,&
 & MGPPCO_Y5 ,MGPPCO_GL5,MGPPCO_GM5,MGPPCO_RR5
USE SURFACE_FIELDS_MIX, ONLY : YSD_VFD, YSD_VF

!**** *CPG_DYN_AD* - Adjoint grid point calculations: non lagged dynamics.

!     Purpose.
!     --------
!           Adjoint grid point calculations: non lagged dynamics
!           + simple physics.

!**   Interface.
!     ----------
!        *CALL* *CPG_DYN_AD(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        CDCONF    : configuration.
!        KST       : first element of work.
!        KEND      : last element of work.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                    'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PGM       : mapping factor.
!        PRCORI    : Coriolis parameter "f = 2 Omega sin(theta)".
!        PGOMVRL   : zonal component of "2 Omega vec a k".
!        PGOMVRM   : meridian component of "2 Omega vec a k".
!        PRATATX   : spherical geometry: zero
!                    plane geometry: 2 S (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        PRATATH   : spherical geometry: 2 tan(theta_bne)/a
!                    (theta_bne = tilted but not stretched sphere latitude)
!                    plane geometry: 2 C (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        POROG     : surface orography.
!        POROGL    : zonal component of "rssavnabla(surf orography)"
!        POROGM    : meridian component of "rssavnabla(surf orography)"
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PDELP0    : hydrostatic pressure depth of layers at t.
!        PRDELP0   : 1/(hydrostatic pressure depth of layers) at t.
!        PLNPR0    : "delta" on layers at time t.
!        PLHU0     : zonal wind time t on interlayers.
!        PLHV0     : meridian wind time t on interlayers.
!        PHI0      : geopotential height "gz" at t on interlayers.
!        PHIF0     : geopotential height "gz" at t on layers.
!        PCP0      : "cp" at t.
!        PR0       : air constant "R" at t.
!        PKAP0     : "kappa = R/cp" at t.
!        PEVEL0    : "etadot d prehyd / d eta" at t.
!                    On interlayers (resp. layers) if LVERTFE=F (resp. T).
!        PVVEL0    : "omega/prehyd" on layers at t.
!        PSDVBC0   : vertical integral of divergence computed in "gpcty",
!                    including the "lrubc" and "delta m=1" contributions
!                    of "etadot d prehyd / d eta".
!        PKENE0    : kinetic energy at t.
!        PSGRTL    : semi-reduced zonal component of the pressure force grad.
!        PSGRTM    : semi-reduced merid. component of the pressure force grad.
!        PGFL      : unified_treatment grid-point fields at t.

!     INPUT/OUTPUT:
!     -------------
!        PGMV      : GMV variables at t-dt and t.
!        PGMVS     : GMVS variables at t-dt and t.
!        PGPPC     : buffer containing some fields used in the PC schemes.
!        PB1       : "SLBUF1" buffer.
!        PB2       : "SLBUF2" buffer.
!        PGMVT1    : GMV variables at t+dt.
!        PGMVT1S   : GMVS variables at t+dt.
!        PGFLT1    : t+dt term for the unified_treatment of grid-point fields
!                    (as input contains the non lagged physics).

!     TRAJECTORY (INPUT):
!     -------------------
!       PRE5,PDELP5,PRDELP5,PLNPR5,
!       PLHU5,PLHV5,
!       PHI5,PHIF5,
!       PCP5,PR5,PKAP5,
!       PEVEL5,PVVEL5,PSDVBC5,
!       PSD_VF5,PGPPC5,
!       They are computed in CPG5_GP, see in CPG5_GP for comments.

!     TRAJECTORY (INOUT):
!     -------------------
!       PGMV5     : GMV variables at t-dt and t (trajectory).
!       PGMV5S    : GMVS variables at t-dt and t (trajectory).
!       PGFL5     : GFL variables at t-dt and t (trajectory).

!     INPUT-TEST:
!     -----------
!       CDLOCK     : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. Yessad, after CPGAD (old part 4 of CPGAD)

! Modifications
! -------------
!   Original     : 12 Jul 2004.
!   Modified by K. Yessad 21-Mar-2006: CPEULDYNAD instead of CPDYNAD+GNHDYNAD.
!   17-Apr-2007 S. Ivatek-S Over dimensioning of PGPNH and PGPNH5 to NFGPNH+1,
!                          boundary checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)       :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)       :: KST
INTEGER(KIND=JPIM),INTENT(IN)       :: KEND
LOGICAL           ,INTENT(IN)       :: LDLADNMI
REAL(KIND=JPRB)   ,INTENT(IN)       :: PDT
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRCORI(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGOMVRL(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGOMVRM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRATATX(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRATATH(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROG(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROGL(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)       :: POROGM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PRE0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PDELP0(NPROMA,0:NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PRDELP0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PLNPR0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PLHU0(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PLHV0(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PHI0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PHIF0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PCP0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PR0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PKAP0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PEVEL0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PVVEL0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PSDVBC0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PKENE0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PSGRTL(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PSGRTM(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMVS(NPROMA,NDIMGMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGPPC(NPROMA,NFGPPC+1)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PB1(NPROMA,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMVT1S(NPROMA,YT1%NDIMS)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRE5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PDELP5(NPROMA,0:NFLEVG+1)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRDELP5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLNPR5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHU5(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PLHV5(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PHI5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PHIF5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PCP5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PR5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PKAP5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PEVEL5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PVVEL5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSDVBC5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSD_VF5(NPROMA,YSD_VFD%NDIM5)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PGPPC5(NPROMA,NFGPPC+1)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMV5(NPROMA,NFLEVG,YT5%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGMV5S(NPROMA,YT5%NDIMS)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5)
CHARACTER(LEN=10) ,INTENT(IN)       :: CDLOCK

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cpeuldynad.intfb.h"
#include "gnhsimad.intfb.h"
#include "lacdynad.intfb.h"
#include "vdiflczad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN_AD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_DYN_AD') CALL ABOR1('CPG_DYN_AD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    NHS iteration: corrective step for LPC_OLD.
!              -------------------------------------------

IF (NCURRENT_ITER > 0 .AND. LPC_OLD) THEN

  ! k.y.: GNHSIMAD has not been yet properly updated according to GNHSIM.

  CALL GNHSIMAD(KST,KEND,&
   & POROGL,POROGM,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
   & PGMV(1,1,YT0%MSVD),&
   & PLHU0,PLHV0,PLNPR0,&
   & PGPPC(1,MGPPCO_Y),PGPPC(1,MGPPCO_RR),&
   & PGPPC(1,MGPPCO_GL),PGPPC(1,MGPPCO_GM),&
   & PGMVT1(1,1,YT1%MSPD),&
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),&
   & PGMV5(1,1,YT5%MSVD),&
   & PLHU5,PLHV5,PLNPR5,&
   & PGPPC5(1,MGPPCO_Y5),PGPPC5(1,MGPPCO_RR5),PGPPC5(1,MGPPCO_GL5),&
   & PGPPC5(1,MGPPCO_GM5))  

ENDIF

!     ------------------------------------------------------------------

!*       2.    Semi-lagrangian scheme 
!              -----------------------

!* Cases nsiter=0, predictor for lpc_old, predictor and corrector for lpc_full.

IF(LSLAG.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))) THEN

!*       2.2   simplified physics.

  IF ((.NOT.LDLADNMI).AND.((.NOT.LMPHYS).OR.LEPHYS).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZAD (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PSD_VF5(1,YSD_VF%YITM%MP5 ),&
       & PHI5,PHIF5,PCP5,PR5,PRDELP5,&
       & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PRE5,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))
    ELSE
      CALL VDIFLCZAD (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PSD_VF5(1,YSD_VF%YITM%MP5 ),&
       & PHI5,PHIF5,PCP5,PR5,PRDELP5,&
       & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PRE5,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))
    ENDIF
  ENDIF

!*       2.1   Semi-lagrangian dynamics (not lagged part).

  ! First collapse the surface pressure increments to a 2-D field
  ! (C0 -> SP9) - from improved vectorization in LARCINAD
  PB1(KST:KEND,MSLB1SP9)=0.0_JPRB
  DO JLEV=1,NFLEVG
    PB1(KST:KEND,MSLB1SP9)=PB1(KST:KEND,MSLB1SP9)&
     & +PB1(KST:KEND,MSLB1C0-NFLSA+JLEV)
  ENDDO

  CALL LACDYNAD(CDCONF,KST,KEND,PDT,&
   & PGFL,&
   & PRE0,PKAP0,PDELP0,PRDELP0,PEVEL0,PVVEL0,PSGRTL,PSGRTM,&
   & PGFL5,&
   & PRE5,PKAP5,PDELP5,PRDELP5,PEVEL5,PVVEL5,&
   & PGM,PRCORI,PGOMVRL,PGOMVRM,&
   & POROG,POROGL,POROGM,&
   & PGMV(1,1,1),PGMVS(1,1),PB1(1,1),PB2(1,1),PGMVT1(1,1,1),PGMVT1S(1,1),&
   & PGMV5(1,1,1),PGMV5S(1,1),&
   & 'LACDYNAD')  

ENDIF

!     ------------------------------------------------------------------

!*       3.    Eulerian scheme.
!              ----------------

!* Cases nsiter=0, predictor for lpc_old, predictor and corrector for lpc_full.

IF (&
 & .NOT.LSLAG.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))&
 & ) THEN

!*       3.2   Simple physics.

! IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
  IF ((.NOT.LDLADNMI).AND.((.NOT.LMPHYS).OR.LEPHYS).AND.LSPHLC) THEN
    CALL VDIFLCZAD (KST,KEND,NPROMA,NFLEVG,&
     & PDT,&
     & PSD_VF5(1,YSD_VF%YITM%MP5 ),&
     & PHI5,PHIF5,PCP5,PR5,PRDELP5,&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PRE5,&
     & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
  ENDIF

!*       3.1   Dynamics with Eulerian advection treatment

  CALL CPEULDYNAD(CDCONF,&
   & KST,KEND,PDT,&
   & PGFL,&
   & PRCORI,PGM,PRATATH,PRATATX,&
   & PSDVBC0,PKENE0,PEVEL0,PVVEL0,PSGRTL,PSGRTM,&
   & PRE0,PRDELP0,PKAP0,&
   & PGFLT1,PGMVT1(1,1,1),PGMVT1S(1,1),PGMV(1,1,1),PGMVS(1,1),&
   & PB2(1,1),&
   & PGMV5(1,1,1),PGFL5,PSDVBC5,PEVEL5,PVVEL5,PRE5,PRDELP5,PKAP5,&
   & 'CPEULDYNAD')

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN_AD',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DYN_AD
