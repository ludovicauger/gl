SUBROUTINE LACDYNAD(CDCONF,KST,KPROF,PDT,&
 & PGFL,&
 & PRE0,PKAP0,PDELP0,PRDELP0,PEVEL0,PVVEL0,PSGRTL,PSGRTM,&
 & PGFL5,&
 & PRE5,PKAP5,PDELP5,PRDELP5,PEVEL5,PVVEL5,&
 & PGM,PRCORI,PGOMVRL,PGOMVRM,&
 & POROG,POROGL,POROGM,&
 & PGMV,PGMVS,PB1,PB2,PGMVT1,PGMVT1S, &
 & PGMV5,PGMV5S, &
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA   ,NFLEVG   ,NFLSA    ,NFLEN
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT9,YT5,YT1
USE YOMCT0   , ONLY : LTWOTL   ,LSPRT
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV  
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF  ,LSIDG    ,&
 & NVLAG    ,NWLAG    ,NTLAG    ,BETADT   ,VESL     ,XIDT     ,&
 & LADVF    ,LIMPF    ,L2TLFF   ,LSETTLST ,LSETTLS  ,LELTRA   ,RCMSLP0
USE YOMSTA   , ONLY : RTSUR
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,RSTRET
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOM_YGFL , ONLY : YGFL, YQ
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,MSLB1GFL9 ,MSLB1C9  ,&
 & MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,MSLB1SP9 ,&
 & MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9
USE PTRSLB2  , ONLY : MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,&
 & MSLB2URL ,MSLB2VRL ,MSLB2WRL

!**** *LACDYNAD* Semi-Lagrangian scheme.  (adjoint version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points.

!     Purpose.
!     --------

!          Dynamic non-linear computations in grid-point space
!          for hydrostatic and NH primitive equations and SL scheme.
!          (adjoint code of NH currently not yet coded).

!          Additional remarks:
!          - notation "prehyds" is for hydrostatic surface pressure.
!          - for input and output upper air variables, values are at full levels
!            if no other information is provided.
!          - NH variables: "P-hat" is the reduced pressure departure;
!            "d-hat" is the reduced pseudo-vertical divergence.
!          - some options coded in the TL are not yet coded
!            in the AD, but the corresponding dummy
!            arguments have been kept even if they are currently useless.

!          This subroutine fills the semi-Lagrangian buffers to be
!          interpolated.

!**   Interface.
!     ----------
!        *CALL* *LACDYNAD(..)

!        Explicit arguments :
!        --------------------

!        INPUT:      
!          CDCONF  - configuration.
!          KST     - first element of work.
!          KPROF   - depth of work.
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.

!        INPUT in TL:   ('5' for corresponding trajectory variables)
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

!        INPUT-OUTPUT in TL:   ('5' for corresponding trajectory variables)
!          PGMV    - GMV variables at t-dt and t.
!          PGMVS   - GMVS variables at t-dt and t.
!          PB1     - "SLBUF1" buffer for interpolations.
!          PB2     - "SLBUF2" buffer.
!          PGMVT1  - GMV variables at t+dt.
!          PGMVT1S - GMVS variables at t+dt.
!          PEDOTT95 to PSPNLT95: trajectory variables.
!          PGMV5,PGMV5S: trajectory for PGMV,PGMVS.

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
!           Called by CPG_DYN_AD.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!   Original : 99/10/13.
!   Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!   Modified 2000-12  by A. Untch: call to LASSIEAD changed
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   Modified 02-01-22 by C. Temperton: case LSPRT=TRUE.
!   O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   K.Yessad      19-Aug-2004 Correct some intent attributes (PDT,PGFL).
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!  ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDELP0(NPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVVEL0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP5(NPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(NPROMA,NFLEVG) 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(NPROMA,NFLEVG,YT5%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(NPROMA,YT5%NDIMS)
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

! - computed in LASURE:
REAL(KIND=JPRB) :: ZREDIV(NPROMA)
! - computed in LASSIE or LANHSI:
REAL(KIND=JPRB) :: ZTOD0  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGAGT0L(NPROMA,NFLEVG),ZGAGT0M(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTOD5  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZBDT(NPROMA)
REAL(KIND=JPRB) :: ZSDIV0(NPROMA)
REAL(KIND=JPRB) :: ZSDIV5(NPROMA)

LOGICAL :: LL2TLFF1,LLSETTLST

REAL(KIND=JPRB) :: ZBETA, ZBT, ZDTS2, ZESGM, ZESGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!  ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lassiead.intfb.h"
#include "lasure.intfb.h"
#include "lattesad.intfb.h"
#include "lattexad.intfb.h"
#include "laventad.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LACDYNAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LACDYNAD') CALL ABOR1('LACDYNAD: BAD NUMBER OF ARGUMENTS!')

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
! In semi-Lagrangian, ozone is always advected if present:

ZTOD0(:,:)=0.0_JPRB
ZGAGT0L(:,:)=0.0_JPRB
ZGAGT0M(:,:)=0.0_JPRB
ZTOD5(:,:)=0.0_JPRB
ZSDIV0(:)=0.0_JPRB
ZSDIV5(:)=0.0_JPRB

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTESAD(NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NVLAG,ZDTS2,ZBDT,XIDT,&
 & RCMSLP0,RTSUR,RD,&
 & NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,&
 & ZESGP,ZESGM,&
 & VDELB,POROG,POROGL,POROGM,&
 & ZSDIV0,PEVEL0,PDELP0,PRE0,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),PGMVS(1,YT0%MSP),&
 & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),PGMV(1,1,YT9%MSPNL),&
 & PB1(1,MSLB1C9),PB1(1,MSLB1SP9),PGMVT1S(1,YT1%MSP),PB2(1,MSLB2SPSI),&
 & PEVEL5,PDELP5,PRE5,&
 & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),PGMV5S(1,YT5%MSP),&
 & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
 & 'LATTESAD')  

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTEXAD(NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NWLAG,NTLAG,&
 & ZDTS2,ZBT,ZBDT,XIDT,&
 & NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,LADVF,L2TLFF,&
 & ZESGP,ZESGM,&
 & ZGAGT0L,ZGAGT0M,ZTOD0,&
 & PSGRTL,PSGRTM,PRCORI,PGOMVRL,PGOMVRM,RCMSLP0,&
 & POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF,&
 & PKAP0,PVVEL0,PRDELP0,PEVEL0,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGFL,&
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,PGMV5(1,1,YT5%MT),&
 & PGMV(1,1,YT9%MUNL),PGMV(1,1,YT9%MVNL),PGMV(1,1,YT9%MTNL),&
 & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0),&
 & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9),PB1(1,MSLB1GFL9),&
 & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
 & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
 & 'LATTEXAD')  

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
CALL LAVENTAD(NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NSTEP,NTRSLTYPE,LTWOTL,LL2TLFF1,LLSETTLST,LELTRA,&
 & PSGRTL,PSGRTM,ZDTS2,PRCORI,&
 & VETAH,PRDELP0,PEVEL0,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
 & PB1(1,MSLB1U9),PB1(1,MSLB1V9),&
 & PRDELP5,PEVEL5,&
 & PGMV(1,1,YT9%MEDOT),&
 & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
 & PB1(1,MSLB1UR9),PB1(1,MSLB1VR9),&
 & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL) )  

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

CALL LASSIEAD(NPROMA,KST,KPROF,NFLEVG,&
 & LTWOTL,LSPRT,LIMPF,RD,RV,&
 & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),PGFL(1,1,YQ%MP),&
 & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
 & PGMV5(1,1,YT5%MDIV),PGFL5(1,1,YQ%MP5),PRCORI,&
 & ZSDIV0,ZTOD0,ZGAGT0L,ZGAGT0M,&
 & ZSDIV5,ZTOD5 )  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LACDYNAD',1,ZHOOK_HANDLE)
END SUBROUTINE LACDYNAD
