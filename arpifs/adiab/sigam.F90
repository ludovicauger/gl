SUBROUTINE SIGAM(KLEV,KLON,PD,PT,PSP,KNLON,KFLEVG)

!**** *SIGAM* - Solve hydrostatic operator in semi-implicit

!     Purpose.
!     --------
!           Operator gamma to compute p.

!**   Interface.
!     ----------
!        *CALL* *SIGAM(...)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE       (output)
!        PT    : TEMPERATURE      (input)
!        PSP   : SURFACE PRESSURE (input)
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED
!        KFLEVG: NUMBER OF ELEMENTS IN A VERTICAL COLUMN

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 09-Oct-2007 by K. YESSAD: possibility to have a specific
!                 value of LVERTFE in the SI linear model.
!      F. Vana + NEC 28-Apr-2009: OpenMP
!      P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMCST   , ONLY : RD
USE YOMDYN   , ONLY : YRDYN
USE YOMVERT  , ONLY : YRVETA, YRVFE
USE YOMCVER  , ONLY : LVERTFE, LRNHC1, LVFE_INTB

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD(1+(KFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(1+(KFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(KNLON) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSPHI(KNLON,0:KFLEVG), ZOUT(KNLON,0:KFLEVG)
REAL(KIND=JPRB) :: ZIN  (KNLON,0:KFLEVG+1)
LOGICAL :: LLVFE
INTEGER(KIND=JPIM) :: IDT, JLEV, JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verint.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(SIALPH=>YRDYN%SIALPH, SILNPR=>YRDYN%SILNPR, SIRPRG=>YRDYN%SIRPRG)
IF (LHOOK) CALL DR_HOOK('SIGAM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    SUM GEOPOTENTIAL, COMPUTES P AND PUT IT IN PD.
!              ----------------------------------------------

IF(LNHDYN.AND.LRNHC1) THEN
  LLVFE=.FALSE.
ELSE
  LLVFE=LVERTFE
ENDIF

IF(LLVFE) THEN

!cdir outerunroll=8
!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
  DO JLEV=1,KFLEVG
!$OMP DO
!DEC$ IVDEP
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZSPHI(JLON,JLEV)=-RD*PT(IDT)*SILNPR(JLEV)*YRVETA%VFE_RDETAH(JLEV)
    ENDDO
!$OMP END DO
  ENDDO
!$OMP END PARALLEL

  IF( LVFE_INTB )THEN
    ZIN(1:KNLON,0)=0.0_JPRB
    ZIN(1:KNLON,KFLEVG+1)=0.0_JPRB
    ZIN(1:KNLON,1:KFLEVG)=ZSPHI(1:KNLON,1:KFLEVG)
    CALL VERINT(KNLON,1,KNLON,KFLEVG+2,KFLEVG+1,YRVFE%RINTBF11,ZIN,ZOUT,1)
  ELSE
    CALL VERINT(KNLON,1,KNLON,KFLEVG,KFLEVG+1,YRVFE%RINTE,ZSPHI(1,1),ZOUT,1)
  ENDIF

!cdir outerunroll=8
!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
  DO JLEV=1,KFLEVG
!$OMP DO
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PD(IDT)=ZOUT(JLON,JLEV-1)+PSP(JLON)*SIRPRG
    ENDDO
!$OMP END DO
  ENDDO
!$OMP END PARALLEL

ELSE

  ZSPHI(:,KFLEVG)=0.0_JPRB

!cdir outerunroll=8
!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
  DO JLEV=KFLEVG,1,-1
!$OMP DO
!DEC$ IVDEP
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZSPHI(JLON,JLEV-1)=ZSPHI(JLON,JLEV)+RD*PT(IDT)*SILNPR(JLEV)
      PD(IDT)=ZSPHI(JLON,JLEV)+SIALPH(JLEV)*RD*PT(IDT)+PSP(JLON)*SIRPRG
    ENDDO
!$OMP END DO
  ENDDO
!$OMP END PARALLEL

ENDIF

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIGAM',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SIGAM
