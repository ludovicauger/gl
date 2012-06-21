SUBROUTINE GNHSIM(KSTART,KPROF,&
 & POROGL, POROGM,&
 & PUT1 ,PVT1  ,PTT1  ,PSPD1 ,PSVD1, PREF1,&
 & PLHU ,PLHV  ,PLNPR,&
 & PE3Y ,PERR ,PEGHL ,PEGHM ,&
 & PGSPD1)   
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL      
USE YOMDYN   , ONLY : SIDPHI   ,TDT      ,BETADT   ,VESL     ,XIDT,&
 & SITLAF  ,SITR  
USE YOMDYNA  , ONLY : NVDVAR   ,NPDVAR

#ifdef DOC
!**** *GNHSIM* - Prepare the "Y" non linear term of D3 in elastic dyn.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver.

!**   Interface.
!     ----------
!        *CALL* *GNHSIM(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        POROGL    : x- component of orography gradient
!        POROGM    : y- component of orography gradient
!        PUT1      : x- component of wind "guess"
!        PVT1      : y- component of wind "guess"
!        PTT1      : temperature "guess"
!        PSPD1     : pressure departure "guess"
!        PSVD1     : pseudo vert. divergence "guess"
!        PREF1     : full level pressure "guess"
!        PLHU      : u-half-level wind "guess"
!        PLHV      : v-half-level wind "guess"
!        PLNPR     : log press thickness "guess"
!        PE3Y      : stranger: "Y" (combined 2*Y(0) - Y(9))
!        PERR      : stranger: "reduced" gas constant level 0
!        PEGHL     : stranger:  half-level x- geopotential gradient level 0
!        PEGHM     : stranger:  half-level y- geopotential gradient level 0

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
!        Radmila Bubnova    *CNRM/GMAP - stage *

!     Modifications.
!     --------------
!      Original : 95-02-23
!      Modified : 95-06-09  F90-LD
!      Modified : 96-04-25  by S. Issara (introducing lagged part GNHSIMLAG)
!      Modified : 97-05-27  by R. Bubnova: phasing to AL06
!      Modified : 98-05-22  by D. Cemas  (Lower BC)
!      Modified : 99-02-01  M. Charron : non-hydrostatic
!      Modified : 99-04-08  by R. El Khatib GPGEOTOP
!      Modified : 00-10-02  C. Fischer : move call inside cpg
!      Modified : 01-03-30  P.Smolikova : term Y comp. for diff. variables 
!                            for pseudo vert. divergence (according to NVDVAR)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ----------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREF1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PE3Y(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PERR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEGHM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGSPD1(NPROMA,NFLEVG) 
!     ----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGPHL      (NPROMA,0:NFLEVG),    ZGPHM  (NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZYY        (NPROMA,  NFLEVG)
REAL(KIND=JPRB) :: ZPPI       (NPROMA) 

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZBDT, ZDELF, ZLVG1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    Depth of work, semi-Lagrangian buffers.
!              -----------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHSIM',0,ZHOOK_HANDLE)
ZBDT = 0.5_JPRB * TDT * BETADT
IF(LSLAG) THEN
  IF(LTWOTL) THEN
    ZBDT = (1.0_JPRB+VESL) * 0.5_JPRB * TDT * (1.0_JPRB+XIDT)
  ELSE
    ZBDT = (1.0_JPRB+VESL) * 0.5_JPRB * TDT * BETADT
  ENDIF
ENDIF
DO JROF=KSTART,KPROF
  ZGPHL(JROF,NFLEVG) = POROGL(JROF)
  ZGPHM(JROF,NFLEVG) = POROGM(JROF)
ENDDO
!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART,KPROF 
    ZGPHL(JROF,JLEV-1) = PEGHL(JROF,JLEV)
    ZGPHM(JROF,JLEV-1) = PEGHM(JROF,JLEV)
  ENDDO
ENDDO

!*          3.    X- term and Y- term
!                 -------------------
DO JLEV=1,NFLEVG
  DO JROF= KSTART,KPROF
    ZDELF  = PLNPR(JROF,JLEV)*PTT1(JROF,JLEV)*PERR(JROF,JLEV)
!* term X at time 1:
    ZLVG1 = ((PLHU(JROF,JLEV)-PUT1(JROF,JLEV))*ZGPHL(JROF,JLEV)&
     & +(PLHV(JROF,JLEV)-PVT1(JROF,JLEV))*ZGPHM(JROF,JLEV)&
     & +(PUT1(JROF,JLEV)-PLHU(JROF,JLEV-1))*ZGPHL(JROF,JLEV-1)&
     & +(PVT1(JROF,JLEV)-PLHV(JROF,JLEV-1))*ZGPHM(JROF,JLEV-1)&
     & )/ZDELF  
!* term Y at the time levels 1

!   calculation of p/pi for diff. variables for pressure departure
    IF (NPDVAR==0) THEN
      ZPPI(JROF) = PSPD1(JROF,JLEV)*SITLAF(JLEV) &
       & /PREF1(JROF,JLEV) + 1.0_JPRB  
    ELSEIF (NPDVAR==1) THEN
      ZPPI(JROF) = PSPD1(JROF,JLEV) + 1.0_JPRB
    ELSEIF (NPDVAR==2) THEN
      ZPPI(JROF) = EXP( PSPD1(JROF,JLEV) )
    ENDIF

    IF (NVDVAR==0) THEN
      ZYY(JROF,JLEV) = PSVD1(JROF,JLEV)*&
       & (SIDPHI(JLEV)/ZDELF - 1.0_JPRB)+ ZLVG1  
    ELSEIF (NVDVAR==1) THEN
      ZYY(JROF,JLEV) = PSVD1(JROF,JLEV)*&
       & ((PTT1(JROF,JLEV)*SIDPHI(JLEV))/(SITR*ZDELF) - 1.0_JPRB)+ ZLVG1  
    ELSEIF (NVDVAR==2) THEN
      ZYY(JROF,JLEV) = PSVD1(JROF,JLEV)*(ZPPI(JROF) - 1.0_JPRB)+ ZLVG1
    ELSEIF (NVDVAR==3) THEN
      ZYY(JROF,JLEV) = ZLVG1
    ENDIF

!* Semi - implicit combination   Y(1) + Y(9) - 2* Y(0)
!  multiplied by 0.5 * beta * delta(t), decentralized
!  if semi-Lagrangian scheme
    IF(LSLAG) THEN
      ZYY (JROF,JLEV) = ZYY(JROF,JLEV) * ZBDT - PE3Y(JROF,JLEV)
    ELSE
      ZYY (JROF,JLEV) = (ZYY(JROF,JLEV) - PE3Y(JROF,JLEV))*ZBDT
    ENDIF
  ENDDO
ENDDO
!     ------------------------------------------------------------------
!*          4.    Copy result to PB2
!                 -------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART, KPROF
    PGSPD1(JROF,JLEV) = ZYY(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHSIM',1,ZHOOK_HANDLE)
END SUBROUTINE GNHSIM
