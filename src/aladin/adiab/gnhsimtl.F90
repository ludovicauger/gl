SUBROUTINE GNHSIMTL(KSTART,KPROF,&
 & POROGL ,POROGM,&
 & PUT1   ,PVT1   ,PTT1   ,PSVD1,&
 & PLHU   ,PLHV   ,PLNPR,&
 & PE3Y   ,PERR   ,PEGHL  ,PEGHM,&
 & PGSPD1,&
 & PUT15  ,PVT15  ,PTT15  ,PSVD15,&
 & PLHU5  ,PLHV5  ,PLNPR5,&
 & PE3Y5  ,PERR5  ,PEGHL5 ,PEGHM5)  
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMDYN   , ONLY : SIDPHI   ,TDT      ,BETADT   

#ifdef DOC
!**** *GNHSIMTL* - Prepare the "Y" non linear term of D3 in elastic dyn.
!                  for the tangent linear model.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver for the tangent linear model.

!**   Interface.
!     ----------
!        *CALL* *GNHSIMTL(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        POROGL    : x- component of orography gradient
!        POROGM    : y- component of orography gradient
!        PUT1      : x- component of wind "guess"
!  trajectory
!        PUT15     : x- component of wind "guess"
!        PVT1      : y- component of wind "guess"
!  trajectory
!        PVT15     : y- component of wind "guess"
!        PTT1      : temperature "guess"
!  trajectory
!        PTT15     : temperature "guess"
!        PSVD1     : vertical divergence "guess"
!  trajectory
!        PSVD15    : vertical divergence "guess"
!        PLHU      : u-half-level wind "guess"
!  trajectory
!        PLHU5     : u-half-level wind "guess"
!        PLHV      : v-half-level wind "guess"
!  trajectory
!        PLHV5     : v-half-level wind "guess"
!        PLNPR     : log press thickness "guess"
!  trajectory
!        PLNPR5    : log press thickness "guess"
!        PE3Y      : stranger: "Y" (combined 2*Y(0) - Y(9))
!  trajectory
!        PE3Y5     : stranger: "Y" (combined 2*Y(0) - Y(9))
!        PERR      : stranger: "reduced" gas constant level 0
!  trajectory
!        PERR5     : stranger: "reduced" gas constant level 0
!        PEGHL     : stranger:half-level x-geopotential gradient level 0
!  trajectory
!        PEGHL5    : stranger:half-level x-geopotential gradient level 0
!        PEGHM     : stranger:half-level y-geopotential gradient level 0
!  trajectory
!        PEGHM5    : stranger:half-level y-geopotential gradient level 0

!        Output:

!        PGSPD1    : result combination: Y(1) + Y(9) - 2* Y(0)
!                    multiplied by 0.5 * BETA * delta(t) decentralized
!                    if semi-Lagrangian scheme.
!                    pointer MSLB2PD1

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ALADIN documentation on non hydrostatic

!     Author.
!     -------
!        Martin Charron    *CNRM/GMAP - visiteur *

!     Modifications.
!     --------------
!      Original : September 1998
!      C. Fischer 00-07-12 add kslb2 and make compliant with DM scanning
!      Modified : 01-03-14  C. Fischer : move call inside cpgtl
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ----------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PE3Y(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PERR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT15(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT15(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT15(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD15(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PE3Y5(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PERR5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHL5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHM5(NPROMA,NFLEVG) 
!*     Pointer blocks.
!      ---------------
!* local arrays:

REAL(KIND=JPRB) :: ZGPHL      (NPROMA,0:NFLEVG),    ZGPHM  (NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZGPHL5     (NPROMA,0:NFLEVG),    ZGPHM5 (NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZYY        (NPROMA,  NFLEVG)

INTEGER(KIND=JPIM) ::  JLEV, JROF

REAL(KIND=JPRB) :: ZBDT, ZDELF, ZDELF5, ZLVG1, ZLVG15
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    Depth of work, semi-Lagrangian buffers.
!              -----------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHSIMTL',0,ZHOOK_HANDLE)
ZBDT = 0.5_JPRB * TDT * BETADT
DO JROF=KSTART,KPROF
  ZGPHL5(JROF,NFLEVG) = POROGL(JROF)
  ZGPHL (JROF,NFLEVG) = 0.0_JPRB
  ZGPHM5(JROF,NFLEVG) = POROGM(JROF)
  ZGPHM (JROF,NFLEVG) = 0.0_JPRB
ENDDO
!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART,KPROF
    ZGPHL5(JROF,JLEV-1) = PEGHL5(JROF,JLEV)
    ZGPHL (JROF,JLEV-1) = PEGHL (JROF,JLEV)
    ZGPHM5(JROF,JLEV-1) = PEGHM5(JROF,JLEV)
    ZGPHM (JROF,JLEV-1) = PEGHM (JROF,JLEV)
  ENDDO
ENDDO

!*          3.    X- term and Y- term
!                 -------------------
DO JLEV=1,NFLEVG
  DO JROF= KSTART,KPROF
    ZDELF5 = PLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*PERR5(JROF,JLEV)
    ZDELF  =  PLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*PERR (JROF,JLEV)&
     & + PLNPR5(JROF,JLEV)*PTT1 (JROF,JLEV)*PERR5(JROF,JLEV)&
     & + PLNPR (JROF,JLEV)*PTT15(JROF,JLEV)*PERR5(JROF,JLEV)  
!* term X at time 1:

    ZLVG15= ((PLHU5(JROF,JLEV)-PUT15(JROF,JLEV))*ZGPHL5(JROF,JLEV)&
     & +(PLHV5(JROF,JLEV)-PVT15(JROF,JLEV))*ZGPHM5(JROF,JLEV)&
     & +(PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1))*ZGPHL5(JROF,JLEV-1)&
     & +(PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1))*ZGPHM5(JROF,JLEV-1)&
     & )/ZDELF5  
    ZLVG1 = 1.0_JPRB/(ZDELF5)**2 * (&
     & (   ( PLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) *ZGPHL (JROF,JLEV  )&
     & +( PLHU (JROF,JLEV)-PUT1 (JROF,JLEV  ) ) *ZGPHL5(JROF,JLEV  )&
     & +( PLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) *ZGPHM (JROF,JLEV  )&
     & +( PLHV (JROF,JLEV)-PVT1 (JROF,JLEV  ) ) *ZGPHM5(JROF,JLEV  )&
     & +( PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1) ) *ZGPHL (JROF,JLEV-1)&
     & +( PUT1 (JROF,JLEV)-PLHU (JROF,JLEV-1) ) *ZGPHL5(JROF,JLEV-1)&
     & +( PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1) ) *ZGPHM (JROF,JLEV-1)&
     & +( PVT1 (JROF,JLEV)-PLHV (JROF,JLEV-1) ) *ZGPHM5(JROF,JLEV-1)&
     & ) * ZDELF5 -&
     & ( ( PLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) *ZGPHL5(JROF,JLEV  )&
     & +( PLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) *ZGPHM5(JROF,JLEV  )&
     & +( PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1) ) *ZGPHL5(JROF,JLEV-1)&
     & +( PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1) ) *ZGPHM5(JROF,JLEV-1) )&
     & * ZDELF              )  
!* term Y at the time levels 1
    ZYY (JROF,JLEV) = SIDPHI(JLEV)/ZDELF5**2 *&
     & (ZDELF5*PSVD1(JROF,JLEV)-ZDELF*PSVD15(JROF,JLEV))&
     & - PSVD1(JROF,JLEV) + ZLVG1  
!* Semi - implicit combination   Y(1) + Y(9) - 2* Y(0)
!  multiplied by 0.5 * beta * delta(t)
    ZYY (JROF,JLEV) = (ZYY (JROF,JLEV) - PE3Y (JROF,JLEV))*ZBDT
  ENDDO
ENDDO
!     ------------------------------------------------------------------
!*          4.    Copy result to PB2
!                 -------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART,KPROF
    PGSPD1(JROF,JLEV) = ZYY(JROF,JLEV)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('GNHSIMTL',1,ZHOOK_HANDLE)
END SUBROUTINE GNHSIMTL
