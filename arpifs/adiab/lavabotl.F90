SUBROUTINE LAVABOTL(YDGEOMETRY,KST,KPROF,LD2TLFF1,PB15,PB1)

!**** *LAVABOTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                VAlues at the BOundaries: Upper and lower extrapolations.

!     Purpose.
!     --------
!          This subroutine do upper and lower extrapolations of
!          semi-lagrangian quantities for extra-levels JLEV=0
!          and JLEV=NFLEVG+1.

!**   Interface.
!     ----------
!        *CALL* *LAVABOTL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST     - first element of work.
!          KPROF   - depth of work.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.

!        INPUT/OUTPUT:
!          PB15    - trajectory version of PB1.
!          PB1     - "SLBUF1" buffer for interpolations.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None
!        Called by LACDYNTL.

!     Reference.
!     ----------
!        Arpege documentation Part I  Chapter 3
!                             Part II Chapter 5 and 6
!        Documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/21
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad Aug 2008: rationalisation of dummy argument interfaces
!        F. Vana  09-Jan-2014 : commented out the LSLPHY code 
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : YRDYN
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB15 , ONLY : YRPTRSLB15
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB15(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB15%NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB1%NFLDSLB1)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JGFL, ISLB1GFL9, ISLB1GFL95
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVABOTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & NTLAG=>YRDYN%NTLAG, NVLAG=>YRDYN%NVLAG, NWLAG=>YRDYN%NWLAG, &
 & MSLB1C9=>YRPTRSLB1%MSLB1C9, MSLB1GFL9=>YRPTRSLB1%MSLB1GFL9, &
 & MSLB1T0=>YRPTRSLB1%MSLB1T0, MSLB1T9=>YRPTRSLB1%MSLB1T9, &
 & MSLB1U0=>YRPTRSLB1%MSLB1U0, MSLB1U9=>YRPTRSLB1%MSLB1U9, &
 & MSLB1UR0=>YRPTRSLB1%MSLB1UR0, MSLB1UR9=>YRPTRSLB1%MSLB1UR9, &
 & MSLB1V0=>YRPTRSLB1%MSLB1V0, MSLB1V9=>YRPTRSLB1%MSLB1V9, &
 & MSLB1VR0=>YRPTRSLB1%MSLB1VR0, MSLB1VR9=>YRPTRSLB1%MSLB1VR9, &
 & MSLB1WR0=>YRPTRSLB1%MSLB1WR0, NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB1C95=>YRPTRSLB15%MSLB1C95, MSLB1GFL95=>YRPTRSLB15%MSLB1GFL95, &
 & MSLB1T05=>YRPTRSLB15%MSLB1T05, MSLB1T95=>YRPTRSLB15%MSLB1T95, &
 & MSLB1U05=>YRPTRSLB15%MSLB1U05, MSLB1U95=>YRPTRSLB15%MSLB1U95, &
 & MSLB1UR05=>YRPTRSLB15%MSLB1UR05, MSLB1UR95=>YRPTRSLB15%MSLB1UR95, &
 & MSLB1V05=>YRPTRSLB15%MSLB1V05, MSLB1V95=>YRPTRSLB15%MSLB1V95, &
 & MSLB1VR05=>YRPTRSLB15%MSLB1VR05, MSLB1VR95=>YRPTRSLB15%MSLB1VR95, &
 & MSLB1WR05=>YRPTRSLB15%MSLB1WR05, NFLDSLB15=>YRPTRSLB15%NFLDSLB15)

!     ------------------------------------------------------------------

!*       1.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS SET TO 0.
!              --------------------------------------------------------

!        1.1   TRAJECTORY CODE
!              This part could be put in a routine named LAVABO5.

! * P[X]RL05 and P[X]RL95 for [X]=U,V,W:
PB15(KST:KPROF,MSLB1UR05)=0.0_JPRB
PB15(KST:KPROF,MSLB1UR05+NFLEVG+1)=0.0_JPRB
PB15(KST:KPROF,MSLB1VR05)=0.0_JPRB
PB15(KST:KPROF,MSLB1VR05+NFLEVG+1)=0.0_JPRB
PB15(KST:KPROF,MSLB1WR05)=0.0_JPRB
PB15(KST:KPROF,MSLB1WR05+NFLEVG+1)=0.0_JPRB
IF (LD2TLFF1) THEN
  PB15(KST:KPROF,MSLB1UR95)=0.0_JPRB
  PB15(KST:KPROF,MSLB1UR95+NFLEVG+1)=0.0_JPRB
  PB15(KST:KPROF,MSLB1VR95)=0.0_JPRB
  PB15(KST:KPROF,MSLB1VR95+NFLEVG+1)=0.0_JPRB
ENDIF

! * P[X]L05 and P[X]L95 for [X]=U,V,T,advected GFL:
PB15(KST:KPROF,MSLB1U95)=0.0_JPRB
PB15(KST:KPROF,MSLB1U95+NFLEVG+1)=0.0_JPRB
PB15(KST:KPROF,MSLB1V95)=0.0_JPRB
PB15(KST:KPROF,MSLB1V95+NFLEVG+1)=0.0_JPRB
PB15(KST:KPROF,MSLB1T95)=0.0_JPRB
PB15(KST:KPROF,MSLB1T95+NFLEVG+1)=0.0_JPRB
DO JGFL=1,NUMFLDS
  IF( YCOMP(JGFL)%LADV ) THEN
    ISLB1GFL95=MSLB1GFL95+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)
    PB15(KST:KPROF,ISLB1GFL95)=0.0_JPRB
    PB15(KST:KPROF,ISLB1GFL95+NFLEVG+1)=0.0_JPRB
  ENDIF
ENDDO

IF (NWLAG /= 2) THEN
  PB15(KST:KPROF,MSLB1U05)=0.0_JPRB
  PB15(KST:KPROF,MSLB1U05+NFLEVG+1)=0.0_JPRB
  PB15(KST:KPROF,MSLB1V05)=0.0_JPRB
  PB15(KST:KPROF,MSLB1V05+NFLEVG+1)=0.0_JPRB
ENDIF
IF (NTLAG /= 2) THEN
  PB15(KST:KPROF,MSLB1T05)=0.0_JPRB
  PB15(KST:KPROF,MSLB1T05+NFLEVG+1)=0.0_JPRB
ENDIF

! * P[X]L05 and P[X]L95 for [X]=SPD,VWV,NHX: not yet coded

! * P[X]L05 and P[X]L95 for [X]=C (continuity equation):
IF (NVLAG == 2.OR.NVLAG == 3) THEN
  PB15(KST:KPROF,MSLB1C95)=0.0_JPRB
  PB15(KST:KPROF,MSLB1C95+NFLEVG+1)=0.0_JPRB
  ! case (LSLINLC1.OR.LSLINLC2): not yet coded.
ENDIF

! * P[X]LP95 for [X]=U,V,T,advected GFL: not yet coded.
! * P[X]L95 for [X]=VCRSSA: not yet coded.
! * P[X]L95_SI (GMV equations, code under LSLINL): not yet coded.


!        1.2   TL CODE
!              This part must be identical to the content of LAVABO for
!              the options existing in the TL code, because LAVABO only
!              contains linear code (could be replaced by a call of LAVABO).

! * P[X]RL0 and P[X]RL9 for [X]=U,V,W:
PB1(KST:KPROF,MSLB1UR0)=0.0_JPRB
PB1(KST:KPROF,MSLB1UR0+NFLEVG+1)=0.0_JPRB
PB1(KST:KPROF,MSLB1VR0)=0.0_JPRB
PB1(KST:KPROF,MSLB1VR0+NFLEVG+1)=0.0_JPRB
PB1(KST:KPROF,MSLB1WR0)=0.0_JPRB
PB1(KST:KPROF,MSLB1WR0+NFLEVG+1)=0.0_JPRB
IF (LD2TLFF1) THEN
  PB1(KST:KPROF,MSLB1UR9)=0.0_JPRB
  PB1(KST:KPROF,MSLB1UR9+NFLEVG+1)=0.0_JPRB
  PB1(KST:KPROF,MSLB1VR9)=0.0_JPRB
  PB1(KST:KPROF,MSLB1VR9+NFLEVG+1)=0.0_JPRB
ENDIF

! * P[X]L0 and P[X]L9 for [X]=U,V,T,advected GFL:
PB1(KST:KPROF,MSLB1U9)=0.0_JPRB
PB1(KST:KPROF,MSLB1U9+NFLEVG+1)=0.0_JPRB
PB1(KST:KPROF,MSLB1V9)=0.0_JPRB
PB1(KST:KPROF,MSLB1V9+NFLEVG+1)=0.0_JPRB
PB1(KST:KPROF,MSLB1T9)=0.0_JPRB
PB1(KST:KPROF,MSLB1T9+NFLEVG+1)=0.0_JPRB
DO JGFL=1,NUMFLDS
  IF( (YCOMP(JGFL)%CSLINT /= 'LAITVSPCQM  ').AND.YCOMP(JGFL)%LADV ) THEN
    ISLB1GFL9=MSLB1GFL9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)
    PB1(KST:KPROF,ISLB1GFL9)=0.0_JPRB
    PB1(KST:KPROF,ISLB1GFL9+NFLEVG+1)=0.0_JPRB
  ENDIF
ENDDO

IF (NWLAG /= 2) THEN
  PB1(KST:KPROF,MSLB1U0)=0.0_JPRB
  PB1(KST:KPROF,MSLB1U0+NFLEVG+1)=0.0_JPRB
  PB1(KST:KPROF,MSLB1V0)=0.0_JPRB
  PB1(KST:KPROF,MSLB1V0+NFLEVG+1)=0.0_JPRB
ENDIF
IF (NTLAG /= 2) THEN
  PB1(KST:KPROF,MSLB1T0)=0.0_JPRB
  PB1(KST:KPROF,MSLB1T0+NFLEVG+1)=0.0_JPRB
ENDIF

! * P[X]L0 and P[X]L9 for [X]=SPD,VWV,NHX: not yet coded.

! * P[X]L0 and P[X]L9 for [X]=C (continuity equation):
IF (NVLAG == 2.OR.NVLAG == 3) THEN
  PB1(KST:KPROF,MSLB1C9)=0.0_JPRB
  PB1(KST:KPROF,MSLB1C9+NFLEVG+1)=0.0_JPRB
  ! case (LSLINLC1.OR.LSLINLC2): not yet coded.
ENDIF

!! * P[X]LP9 for [X]=U,V,T,advected GFL:
!IF( LSLPHY ) THEN
!  Note: There is no point in doing anything in the TL code for
!     LSLPHY=true. This option is so far exclusive to the NL 
!     model only. It could be harmlessly used in various TL/AD
!     configurations affecting strictly the NL part there.
!     If someone feels the necessity to use any LSLPHY code
!     here he/she is kindly invited to code it consistenty
!     for whole TL/AD models. 
!ENDIF

! * P[X]L9 for [X]=VCRSSA: not yet coded.
! * P[X]L9_SI (GMV equations, code under LSLINL): not yet coded.

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LAVABOTL',1,ZHOOK_HANDLE)
END SUBROUTINE LAVABOTL

