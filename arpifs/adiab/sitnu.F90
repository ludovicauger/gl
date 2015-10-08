SUBROUTINE SITNU(YDDIMV,KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SITNU*   - Continuity equation for semi-implicit.

!     Purpose.
!     --------
!           Evaluate operators Tau and Nu in semi-implicit.

!**   Interface.
!     ----------
!        *CALL* *SITNU(...)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE
!        PT    : TEMPERATURE
!        PSP   : SURFACE PRESSURE
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 09-Oct-2007 by K. YESSAD: possibility to have a specific
!                 value of LVERTFE in the SI NH linear model.
!      F. Vana + NEC 28-Apr-2009: OpenMP + optimization
!      P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!      G. Mozdzynski Oct 2012: OpenMP optimization
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMCST   , ONLY : RKAPPA
USE YOMDYN   , ONLY : YRDYN
USE YOMVERT  , ONLY : YRVETA, YRVFE
USE YOMCVER  , ONLY : LVERTFE, LRNHC1, LVFE_INTB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD(1+(YDDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT(1+(YDDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSP(KNLON) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(KNLON,0:YDDIMV%NFLEVG), ZOUT(KNLON,0:YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIN  (KNLON,0:YDDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSDIVX(0:YDDIMV%NFLEVG,KNLON)
LOGICAL :: LLVFE
INTEGER(KIND=JPIM) :: IDT, JLEV, JLON
REAL(KIND=JPRB) :: ZREC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SITNU',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & SIALPH=>YRDYN%SIALPH, SIDELP=>YRDYN%SIDELP, SILNPR=>YRDYN%SILNPR, &
 & SIRDEL=>YRDYN%SIRDEL, SIRPRN=>YRDYN%SIRPRN, SITLAF=>YRDYN%SITLAF, &
 & SITR=>YRDYN%SITR)

!     ------------------------------------------------------------------

!*       1.    SUM DIVERGENCE AND COMPUTES TEMPERATURE.
!              ----------------------------------------

IF(LNHDYN.AND.LRNHC1) THEN
  LLVFE=.FALSE.
ELSE
  LLVFE=LVERTFE
ENDIF

IF(LLVFE) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLON=1,KNLON
    DO JLEV=1,NFLEVG
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZSDIV(JLON,JLEV)=PD(IDT)*SIDELP(JLEV)*YRVETA%VFE_RDETAH(JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF (KNLON>=1) THEN
    IF( LVFE_INTB )THEN
      ZIN(1:KNLON,0)=0.0_JPRB
!DEC$ IVDEP
      ZIN(1:KNLON,NFLEVG+1)=0.0_JPRB
      ZIN(1:KNLON,1:NFLEVG)=ZSDIV(1:KNLON,1:NFLEVG)
      CALL VERINT(KNLON,1,KNLON,NFLEVG+2,NFLEVG+1,YRVFE%RINTBF11,ZIN,ZOUT,0)
    ELSE
      CALL VERINT(KNLON,1,KNLON,NFLEVG,NFLEVG+1,YRVFE%RINTE,ZSDIV(1,1),ZOUT,0)
    ENDIF
  ENDIF
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT,ZREC)
  DO JLON=1,KNLON
    DO JLEV=1,NFLEVG
      ZREC=1.0_JPRB/SITLAF(JLEV)
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PT(IDT)=RKAPPA*SITR*ZOUT(JLON,JLEV-1)*ZREC
    ENDDO
    PSP(JLON)=ZOUT(JLON,NFLEVG)*SIRPRN
  ENDDO
!$OMP END PARALLEL DO
ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLON=1,KNLON
    ZSDIVX(0,JLON)=0.0_JPRB
    DO JLEV=1,NFLEVG
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZSDIVX(JLEV,JLON)=ZSDIVX(JLEV-1,JLON)+PD(IDT)*SIDELP(JLEV)
      PT(IDT)=RKAPPA*SITR*(SIRDEL(JLEV)*SILNPR(JLEV)*ZSDIVX(JLEV-1,&
       & JLON)&
       & +SIALPH(JLEV)*PD(IDT))  
    ENDDO
    PSP(JLON)=ZSDIVX(NFLEVG,JLON)*SIRPRN
  ENDDO
!$OMP END PARALLEL DO
ENDIF
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SITNU',1,ZHOOK_HANDLE)
END SUBROUTINE SITNU
