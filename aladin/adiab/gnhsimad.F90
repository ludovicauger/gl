SUBROUTINE GNHSIMAD(KSTART,KPROF,&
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
USE YOMCT0   , ONLY : LSLAG    
USE YOMDYN   , ONLY : SIDPHI   ,TDT      ,BETADT   
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *GNHSIMAD* - Prepare the "Y" non linear term of D3 in elastic dyn.
!                  for the adjoint model.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver for the adjoint model.

!**   Interface.
!     ----------
!        *CALL* *GNHSIMAD(...)*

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

!        In/Output:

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
!      Original : November 1998
!      Modified 99-12-27 by C. Fischer: add call to rdittrajm for nsiter>0
!      C. Fischer 00-07-12 add kslb2 and make compliant with DM scanning
!      Modified : 01-03-14  C. Fischer : move call inside cpgad
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ----------------------------------------------------------------------
#endif

!*     Pointer blocks.
!      ---------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLHU(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLHV(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLNPR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PE3Y(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PERR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEGHL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEGHM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGSPD1(NPROMA,NFLEVG) 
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

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       1.    Depth of work, semi-Lagrangian buffers.
!              -----------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHSIMAD',0,ZHOOK_HANDLE)
ZBDT = 0.5_JPRB * TDT * BETADT

IF(LSLAG) THEN
  WRITE(NULOUT,'(A)') ' ADJOINT OF SEMILAGRANGIAN NOT CODED'
  CALL ABOR1('GNHSIMAD')
ENDIF

!     ------------------------------------------------------------------
ZGPHL  = 0.0_JPRB
ZGPHM  = 0.0_JPRB
ZYY    = 0.0_JPRB
ZDELF  = 0.0_JPRB
ZLVG1  = 0.0_JPRB

DO JROF=KSTART,KPROF
  ZGPHL5(JROF,NFLEVG) = POROGL(JROF)
  ZGPHM5(JROF,NFLEVG) = POROGM(JROF)
ENDDO
!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds (trajectory).
!                 ----------------------------------------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART,KPROF
    ZGPHL5(JROF,JLEV-1) = PEGHL5(JROF,JLEV)
    ZGPHM5(JROF,JLEV-1) = PEGHM5(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*          4.    Copy result to PB2
!                 -------------------
DO JLEV = NFLEVG,1,-1
  DO JROF = KPROF,KSTART,-1
    ZYY(JROF,JLEV) = ZYY(JROF,JLEV) + PGSPD1(JROF,JLEV)
    PGSPD1(JROF,JLEV) = 0.0_JPRB
  ENDDO
ENDDO

!*          3.    X- term and Y- term
!                 -------------------
DO JLEV=NFLEVG,1,-1
  DO JROF=KPROF,KSTART,-1
    ZDELF5 = PLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*PERR5(JROF,JLEV)
    ZLVG15= ((PLHU5(JROF,JLEV)-PUT15(JROF,JLEV))*ZGPHL5(JROF,JLEV)&
     & +(PLHV5(JROF,JLEV)-PVT15(JROF,JLEV))*ZGPHM5(JROF,JLEV)&
     & +(PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1))*ZGPHL5(JROF,JLEV-1)&
     & +(PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1))*ZGPHM5(JROF,JLEV-1)&
     & )/ZDELF5  

    PE3Y (JROF,JLEV)=PE3Y (JROF,JLEV)-ZBDT*ZYY (JROF,JLEV)
    ZYY (JROF,JLEV)=ZYY (JROF,JLEV)*ZBDT

    PSVD1(JROF,JLEV)=PSVD1(JROF,JLEV)+(SIDPHI(JLEV)/ZDELF5-1.0_JPRB)*&
     & ZYY (JROF,JLEV)  
    ZDELF=ZDELF-SIDPHI(JLEV)/ZDELF5**2 *PSVD15(JROF,JLEV)*ZYY (JROF,JLEV)
    ZLVG1=ZLVG1+ZYY (JROF,JLEV)
    ZYY (JROF,JLEV)=0.0_JPRB

    ZGPHL (JROF,JLEV  )=ZGPHL (JROF,JLEV  )+1.0_JPRB/ZDELF5 *&
     & ( PLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) * ZLVG1  
    PLHU (JROF,JLEV)=PLHU (JROF,JLEV)+1.0_JPRB/ZDELF5 *&
     & ZGPHL5(JROF,JLEV  ) * ZLVG1  
    PUT1 (JROF,JLEV  )=PUT1 (JROF,JLEV  )-1.0_JPRB/ZDELF5 *&
     & (ZGPHL5(JROF,JLEV  ) - ZGPHL5(JROF,JLEV-1)) * ZLVG1  
    ZGPHM (JROF,JLEV  )=ZGPHM (JROF,JLEV  )+1.0_JPRB/ZDELF5 *&
     & ( PLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) * ZLVG1  
    PLHV (JROF,JLEV)=PLHV (JROF,JLEV)+1.0_JPRB/ZDELF5 *&
     & ZGPHM5(JROF,JLEV  ) * ZLVG1  
    PVT1 (JROF,JLEV  )=PVT1 (JROF,JLEV  )-1.0_JPRB/ZDELF5 *&
     & (ZGPHM5(JROF,JLEV  ) - ZGPHM5(JROF,JLEV-1)) * ZLVG1  
    ZGPHL (JROF,JLEV-1)=ZGPHL (JROF,JLEV-1)+1.0_JPRB/ZDELF5 *&
     & ( PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1) ) * ZLVG1  
    PLHU (JROF,JLEV-1)=PLHU (JROF,JLEV-1)-1.0_JPRB/ZDELF5 *&
     & ZGPHL5(JROF,JLEV-1) * ZLVG1  
    ZGPHM (JROF,JLEV-1)=ZGPHM (JROF,JLEV-1)+1.0_JPRB/ZDELF5 *&
     & ( PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1) ) * ZLVG1  
    PLHV (JROF,JLEV-1)=PLHV (JROF,JLEV-1)-1.0_JPRB/ZDELF5 *&
     & ZGPHM5(JROF,JLEV-1) * ZLVG1  
    ZDELF=ZDELF-1.0_JPRB/(ZDELF5)**2 *&
     & ( ( PLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) *ZGPHL5(JROF,JLEV  )&
     & +( PLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) *ZGPHM5(JROF,JLEV  )&
     & +( PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1) ) *ZGPHL5(JROF,JLEV-1)&
     & +( PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1) ) *ZGPHM5(JROF,JLEV-1) )&
     & * ZLVG1  
    ZLVG1=0.0_JPRB

    PERR (JROF,JLEV)=PERR (JROF,JLEV)+&
     & PLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*ZDELF  
    PTT1 (JROF,JLEV)=PTT1 (JROF,JLEV)+&
     & PLNPR5(JROF,JLEV)*PERR5(JROF,JLEV)*ZDELF  
    PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)+PTT15(JROF,JLEV)*PERR5(JROF,JLEV)*ZDELF
    ZDELF=0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------

DO JLEV = NFLEVG,1,-1
  DO JROF = KPROF,KSTART,-1
    PEGHL (JROF,JLEV)=PEGHL (JROF,JLEV)+ZGPHL (JROF,JLEV-1)
    ZGPHL (JROF,JLEV-1)=0.0_JPRB
    PEGHM (JROF,JLEV)=PEGHM (JROF,JLEV)+ZGPHM (JROF,JLEV-1)
    ZGPHM (JROF,JLEV-1)=0.0_JPRB
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('GNHSIMAD',1,ZHOOK_HANDLE)
END SUBROUTINE GNHSIMAD
