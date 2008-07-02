SUBROUTINE LACDYNTL(CDCONF,KST,KPROF,PDT,&
 & PUT95 ,PVT95,&
 & PGFL,&
 & PRE0,PKAP0,PDELP0,PRDELP0,PEVEL0,PVVEL0,PSGRTL,PSGRTM,&
 & PGFL5,&
 & PRE5,PKAP5,PDELP5,PRDELP5,PEVEL5,PVVEL5,PSGRT5L,PSGRT5M,&
 & PGM,PRCORI,PGOMVRL,PGOMVRM,&
 & POROG,POROGL,POROGM,&
 & PGMV,PGMVS,PB1,PB2,PGMVT1,PGMVT1S, &
 & PEDOTT95,PUNLT95,PVNLT95,PTNLT95,PSPNLT95,&
 & PGMV5,PGMV5S,PB15, &
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA   ,NFLEVG   ,NFLSA    ,NFLEN
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1,NFLDSLB15
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT9,YT5,YT1
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : LTWOTL   ,LSPRT
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV  
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF  ,LSIDG    ,&
 & NVLAG   ,NWLAG    ,NTLAG    ,BETADT   ,VESL    ,XIDT     ,&
 & LADVF   ,LIMPF    ,L2TLFF   ,LSETTLST ,LSETTLS  ,LELTRA  ,RCMSLP0  
USE YOMSTA   , ONLY : RTSUR
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,RSTRET
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOM_YGFL , ONLY : YGFL, YQ
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,MSLB1GFL9 ,MSLB1C9  ,&
 & MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,MSLB1SP9 ,&
 & MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,&
 & MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1GFLP9
USE PTRSLB15 , ONLY : MSLB1U95 ,MSLB1V95 ,MSLB1T95 ,MSLB1GFL95,MSLB1C95 ,&
 & MSLB1U05 ,MSLB1V05 ,MSLB1T05 ,MSLB1SP95,&
 & MSLB1UR05,MSLB1VR05,MSLB1WR05,MSLB1UR95,MSLB1VR95
USE PTRSLB2  , ONLY : MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,&
 & MSLB2U15 ,MSLB2V15 ,MSLB2URL ,MSLB2VRL ,MSLB2WRL ,&
 & MSLB2URL5,MSLB2VRL5,MSLB2WRL5

!**** *LACDYNTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points.

!     Purpose.
!     --------

!          Dynamic non-linear computations in grid-point space
!          for hydrostatic and NH primitive equations and SL scheme.

!          Additional remarks:
!          - notation "prehyds" is for hydrostatic surface pressure.
!          - for input and output upper air variables, values are at full levels
!            if no other information is provided.
!          - NH variables: "P-hat" is the reduced pressure departure;
!            "d-hat" is the reduced pseudo-vertical divergence.

!          This subroutine fills the semi-Lagrangian buffers to be
!          interpolated.

!**   Interface.
!     ----------
!        *CALL* *LACDYNTL(..)

!        Explicit arguments :
!        --------------------

!        INPUT:      ('5' for corresponding trajectory variables)
!          CDCONF  - configuration.
!          KST     - first element of work.
!          KPROF   - depth of work.
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!          PGFL    - GFL variables at full levels.
!          PRE0    - hydrostatic pressure "prehyd" at half levels at t.
!          PKAP0   - "R/cp" at full levels at t.
!          PDELP0  - pressure depth of layers at t.
!          PRDELP0 - 1/PDELP0 at t.
!          PEVEL0  - "(etadot d prehyd/d eta)" at half levels at t.
!          PVVEL0  - "omega/prehyd" at full levels at t.
!          PSGRTL  - zonal component of the pressure force term
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force term.
!          PGM     - mapping factor.
!          PRCORI  - Coriolis parameter "f = 2 Omega sin(theta)".
!          PGOMVRL - zonal component of "2 Omega vec a k".
!          PGOMVRM - meridian component of "2 Omega vec a k".
!          POROG   - surface orography.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.

!        INPUT/OUTPUT:   ('5' for corresponding trajectory variables)
!          PGMV    - GMV variables at t-dt and t.
!          PGMVS   - GMVS variables at t-dt and t.
!          PB1     - "SLBUF1" buffer for interpolations.
!          PB2     - "SLBUF2" buffer.
!          PGMVT1  - GMV variables at t+dt.
!          PGMVT1S - GMVS variables at t+dt.
!          PEDOTT95 to PSPNLT95: trajectory variables. 
!          PGMV5,PGMV5S,PB15: trajectory for PGMV,PGMVS,PB1.

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           Called by CPG_DYN_TL.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!   Original : 99/08/11.
!   Clive Temperton 00-11-06 : bugfix for ozone advection.
!   A. Untch 2000-12: changes to call to LASSIETL
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   K.Yessad      19-Aug-2004 Correct some intent attributes (PDT,PGFL).
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!  ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP0(NPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP5(NPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGOMVRL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGOMVRM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(NPROMA,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(NPROMA,NFLEVG,YT5%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(NPROMA,YT5%NDIMS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB15(NPROMA,NFLDSLB15)
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!  ------------------------------------------------------------------

! * computed in LASURE:
REAL(KIND=JPRB) :: ZREDIV(NPROMA)
! * computed in LASSIETL or LANHSITL:
REAL(KIND=JPRB) :: ZTOD0  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGAGT0L(NPROMA,NFLEVG),ZGAGT0M(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTOD5  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGAGT5L(NPROMA,NFLEVG),ZGAGT5M(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZBDT(NPROMA)
REAL(KIND=JPRB) :: ZSDIV0(NPROMA)
REAL(KIND=JPRB) :: ZSDIV5(NPROMA)

LOGICAL :: LL2TLFF1, LLSETTLST

REAL(KIND=JPRB) :: ZBETA, ZBT, ZDTS2, ZESGM, ZESGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lassietl.intfb.h"
#include "lasure.intfb.h"
#include "lattestl.intfb.h"
#include "lattextl.intfb.h"
#include "lavabotl.intfb.h"
#include "laventtl.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LACDYNTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LACDYNTL') CALL ABOR1('LACDYNTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

! Remark: T/L of LASURE is not needed - results depend on 
! control variable only in the case of the vertically
! non-interpolating scheme [not allowed]

CALL LASURE(CDCONF,BETADT,LSIDG,&
 & NPROMA,KST,KPROF,RSTRET,PDT,VESL,&
 & LEPHYS,LMPHYS,LAGPHY,L2TLFF,&
 & PGM,&
 & ZDTS2,ZBETA,ZBT,&
 & LL2TLFF1,&
 & ZBDT,ZREDIV,ZESGP,ZESGM &
 & )  

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

CALL LASSIETL(NPROMA,KST,KPROF,NFLEVG,&
 & LTWOTL,LSPRT,LIMPF,&
 & RD,RV,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),PGFL(1,1,YQ%MP),&
 & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
 & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),PGFL5(1,1,YQ%MP5),&
 & PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
 & PRCORI,&
 & ZSDIV0,ZTOD0,ZGAGT0L,ZGAGT0M,&
 & ZSDIV5,ZTOD5,ZGAGT5L,ZGAGT5M )  

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
CALL LAVENTTL(NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NSTEP,NTRSLTYPE,LTWOTL,LL2TLFF1,LLSETTLST,LELTRA,&
 & PSGRTL,PSGRTM,ZDTS2,PRCORI,&
 & VETAH,PRDELP0,PEVEL0,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
 & PB1(1,MSLB1U9),PB1(1,MSLB1V9),&
 & PSGRT5L,PSGRT5M,PRDELP5,PEVEL5,&
 & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PUT95,PVT95,&
 & PGMV(1,1,YT9%MEDOT),PEDOTT95,&
 & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
 & PB1(1,MSLB1UR9),PB1(1,MSLB1VR9),&
 & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL),&
 & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
 & PB15(1,MSLB1UR95),PB15(1,MSLB1VR95),&
 & PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5),PB2(1,MSLB2WRL5) )  

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTEXTL(NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NWLAG,NTLAG,&
 & ZDTS2,ZBT,ZBDT,XIDT,&
 & NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,LADVF,L2TLFF,&
 & ZESGP,ZESGM,&
 & ZGAGT0L,ZGAGT0M,ZTOD0,&
 & PSGRTL,PSGRTM,PRCORI,PGOMVRL,PGOMVRM,RCMSLP0,&
 & POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF,&
 & PKAP0,PVVEL0,PRDELP0,PEVEL0,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGFL,&
 & ZGAGT5L,ZGAGT5M,ZTOD5,PSGRT5L,PSGRT5M,&
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,&
 & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PGFL5,&
 & PGMV(1,1,YT9%MUNL),PGMV(1,1,YT9%MVNL),PGMV(1,1,YT9%MTNL),&
 & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0),&
 & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9),PB1(1,MSLB1GFL9),&
 & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
 & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
 & PUNLT95,PVNLT95,PTNLT95,&
 & PB15(1,MSLB1U05),PB15(1,MSLB1V05),PB15(1,MSLB1T05),&
 & PB15(1,MSLB1U95),PB15(1,MSLB1V95),PB15(1,MSLB1T95),PB15(1,MSLB1GFL95),&
 & PB2(1,MSLB2U15),PB2(1,MSLB2V15),&
 & 'LATTEXTL')  

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTESTL(NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NVLAG,ZDTS2,ZBDT,XIDT,&
 & RCMSLP0,RTSUR,RD,&
 & NSTEP,NTRSLTYPE,LTWOTL,&
 & LSETTLS,&
 & ZESGP,ZESGM,&
 & VDELB,POROG,POROGL,POROGM,&
 & ZSDIV0,PEVEL0,PDELP0,PRE0,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),PGMVS(1,YT0%MSP),&
 & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),PGMV(1,1,YT9%MSPNL),&
 & PB1(1,MSLB1C9),PB1(1,MSLB1SP9),PGMVT1S(1,YT1%MSP),PB2(1,MSLB2SPSI),&
 & ZSDIV5,PEVEL5,PDELP5,PRE5,&
 & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),PGMV5S(1,YT5%MSP),&
 & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
 & PSPNLT95,PB15(1,MSLB1C95),PB15(1,MSLB1SP95),&
 & 'LATTESTL')  

!     ------------------------------------------------------------------

!*       7.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              ----------------------------------------------

CALL LAVABOTL(NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NVLAG,NWLAG,NTLAG,&
 & LSLPHY,LL2TLFF1,&
 & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9),&
 & PB1(1,MSLB1GFL9),PB1(1,MSLB1C9),&
 & PB15(1,MSLB1U95),PB15(1,MSLB1V95),PB15(1,MSLB1T95),&
 & PB15(1,MSLB1GFL95),PB15(1,MSLB1C95),&
 & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0),&
 & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
 & PB1(1,MSLB1UR9),PB1(1,MSLB1VR9),&
 & PB15(1,MSLB1U05),PB15(1,MSLB1V05),PB15(1,MSLB1T05),&
 & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
 & PB15(1,MSLB1UR95),PB15(1,MSLB1VR95),&
 & PB1(1,MSLB1UP9),PB1(1,MSLB1VP9),PB1(1,MSLB1TP9),PB1(1,MSLB1GFLP9),&
 & 'LAVABOTL')  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LACDYNTL',1,ZHOOK_HANDLE)
END SUBROUTINE LACDYNTL
