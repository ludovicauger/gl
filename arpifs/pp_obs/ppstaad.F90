SUBROUTINE PPSTAAD(CDATM,KPROMA,KSTART,KPROF,KLEVP,KLOLEV,&
 & PRPRES,PLNPRES,PSTT,PSTFI,&
 & PRPRES5)  

!**** *PPSTAAD*  - Integrate the STANDARD ATMOSPHERE - ADJOINT

!     Purpose.
!     --------
!           Integrate STANDARD ATMOSPHERE for geopotental.

!**   Interface.
!     ----------
!        *CALL* *PPSTAAD(KPROMA,KSTART,KPROF,KLEVP,KLOLEV
!                       ,PRPRES,PLNPRES,PSTT,PSTFI
!                       ,PRPRES5)

!        Explicit arguments :
!        --------------------
!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KLEVP                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        PRPRES(KPROMA,KLEVP)      - LIST OF PRESSURES                 (INPUT)
!        PLNPRES(KPROMA,KLEVP)     - LOG(PRPRES)                      (INPUT)
!        PSTT(KPROMA,KLEVP)        - ICAO TEMPERATURE                  (OUTPUT)
!        PSTFI(KPROMA,KLEVP)       - ICAO GEOPOTENTIAL                 (OUTPUT)

!        PRPRES5(KPROMA,KLEVP)     - LIST OF PRESSURES                 (INPUT-T)

!        Implicit arguments :
!        --------------------
!        Common YOMSTA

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
!        Erik Andersson ECMWF

!     Modifications.
!     --------------
!        Original : 82-04-10
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG, RD
USE YOMVERT  , ONLY : YRVAB
USE YOMSTA   , ONLY : YRSTA

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVP 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDATM
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOLEV 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRPRES(KPROMA,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLNPRES(KPROMA,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSTT(KPROMA,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSTFI(KPROMA,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPRES5(KPROMA,KLEVP) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPRO(KPROMA,KLEVP)

INTEGER(KIND=JPIM) :: JPPRO

PARAMETER (JPPRO=9)
REAL(KIND=JPRB) :: ZZ(JPPRO),ZDTDZ(JPPRO),ZT(JPPRO),ZP(JPPRO)
REAL(KIND=JPRB) :: ZIP(JPPRO),ZIDTDZ(JPPRO)

INTEGER(KIND=JPIM) :: IPR, JJPR, JL, JLEV

LOGICAL :: LLPREF

REAL(KIND=JPRB) :: ZROG, ZSTZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPSTAAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Initialize YOMSTA.
!              ------------------

!      ZZ : Altitude du changement de gradient vertical de temperarure
!      ZP : Pression a cette altitude
!      ZT : Temperature a cette meme altitude
!      ZDTDZ : Gradient vertical de temperature au-dessus de cette altitude

!*    1.0 INITIALISATION DE ZZ ET DE ZDTDZ

LLPREF=CDATM == 'PPREF'
DO JJPR=1,JPPRO
  IF(.NOT.LLPREF) THEN
    IF(JJPR == 1) THEN
      ZZ(1)=0.0_JPRB
      ZT(1)=YRSTA%RTSUR
      ZP(1)=YRVAB%VP00
      ZDTDZ(1)=YRSTA%RDTDZ1
    ELSEIF(JJPR == 2) THEN
      ZZ(2)=YRSTA%RZTROP
      ZT(2)=YRSTA%RTTROP
      ZP(2)=YRSTA%RPTROP
      ZDTDZ(2)=YRSTA%RDTDZ2
    ELSEIF(JJPR == 3) THEN
      ZZ(3)=YRSTA%RZSTRA
      ZT(3)=YRSTA%RTSTRA
      ZP(3)=YRSTA%RPSTRA
      ZDTDZ(3)=YRSTA%RDTDZ3
    ELSEIF(JJPR == 4) THEN
      ZZ(4)=YRSTA%RZSTR2
      ZT(4)=YRSTA%RTSTR2
      ZP(4)=YRSTA%RPSTR2
      ZDTDZ(4)=YRSTA%RDTDZ4
    ELSEIF(JJPR == 5) THEN
      ZZ(5)=YRSTA%RZSTPO
      ZT(5)=YRSTA%RTSTPO
      ZP(5)=YRSTA%RPSTPO
      ZDTDZ(5)=YRSTA%RDTDZ5
    ELSEIF(JJPR == 6) THEN
      ZZ(6)=YRSTA%RZMESO
      ZT(6)=YRSTA%RTMESO
      ZP(6)=YRSTA%RPMESO
      ZDTDZ(6)=YRSTA%RDTDZ6
    ELSEIF(JJPR == 7) THEN
      ZZ(7)=YRSTA%RZMES2
      ZT(7)=YRSTA%RTMES2
      ZP(7)=YRSTA%RPMES2
      ZDTDZ(7)=YRSTA%RDTDZ7
    ELSEIF(JJPR == 8) THEN
      ZZ(8)=YRSTA%RZMEPO
      ZT(8)=YRSTA%RTMEPO
      ZP(8)=YRSTA%RPMEPO
      ZDTDZ(8)=YRSTA%RDTDZ8
    ELSEIF(JJPR == 9) THEN
      ZZ(9)=YRSTA%RZABOV
      ZT(9)=YRSTA%RTABOV
      ZP(9)=YRSTA%RPABOV
      ZDTDZ(9)=YRSTA%RDTDZ9
    ENDIF
  ELSE
    IF(JJPR == 1) THEN
      ZZ(1)=0.0_JPRB
      ZT(1)=YRSTA%VTSUR
      ZP(1)=YRVAB%VP00
      ZDTDZ(1)=YRSTA%VDTDZ1
    ELSEIF(JJPR == 2) THEN
      ZZ(2)=YRSTA%VZTROP
      ZT(2)=YRSTA%VTTROP
      ZP(2)=YRSTA%VPTROP
      ZDTDZ(2)=YRSTA%VDTDZ2
    ELSEIF(JJPR == 3) THEN
      ZZ(3)=YRSTA%VZSTRA
      ZT(3)=YRSTA%VTSTRA
      ZP(3)=YRSTA%VPSTRA
      ZDTDZ(3)=YRSTA%VDTDZ3
    ELSEIF(JJPR == 4) THEN
      ZZ(4)=YRSTA%VZSTR2
      ZT(4)=YRSTA%VTSTR2
      ZP(4)=YRSTA%VPSTR2
      ZDTDZ(4)=YRSTA%VDTDZ4
    ELSEIF(JJPR == 5) THEN
      ZZ(5)=YRSTA%VZSTPO
      ZT(5)=YRSTA%VTSTPO
      ZP(5)=YRSTA%VPSTPO
      ZDTDZ(5)=YRSTA%VDTDZ5
    ELSEIF(JJPR == 6) THEN
      ZZ(6)=YRSTA%VZMESO
      ZT(6)=YRSTA%VTMESO
      ZP(6)=YRSTA%VPMESO
      ZDTDZ(6)=YRSTA%VDTDZ6
    ELSEIF(JJPR == 7) THEN
      ZZ(7)=YRSTA%VZMES2
      ZT(7)=YRSTA%VTMES2
      ZP(7)=YRSTA%VPMES2
      ZDTDZ(7)=YRSTA%VDTDZ7
    ELSEIF(JJPR == 8) THEN
      ZZ(8)=YRSTA%VZMEPO
      ZT(8)=YRSTA%VTMEPO
      ZP(8)=YRSTA%VPMEPO
      ZDTDZ(8)=YRSTA%VDTDZ8
    ELSEIF(JJPR == 9) THEN
      ZZ(9)=YRSTA%VZABOV
      ZT(9)=YRSTA%VTABOV
      ZP(9)=YRSTA%VPABOV
      ZDTDZ(9)=YRSTA%VDTDZ9
    ENDIF
  ENDIF
ENDDO

DO JJPR=1,JPPRO
  ZIP(JJPR)=1.0_JPRB/ZP(JJPR)
  IF (ZDTDZ(JJPR) == 0.0_JPRB) THEN
    ZIDTDZ(JJPR)=0.0_JPRB
  ELSE
    ZIDTDZ(JJPR)=1.0_JPRB/ZDTDZ(JJPR)
  ENDIF
ENDDO

!*    1.2 Calcul de l'Altitude (ZSTZ), la Temperature (PSTT),
!         le Geopotentiel (PSTFI).

DO JLEV=KLOLEV,KLEVP
  DO JL=KSTART,KPROF
    IF(PRPRES5(JL,JLEV) >= ZP(2)) THEN
      IPRO(JL,JLEV)=1
    ELSEIF(PRPRES5(JL,JLEV) >= ZP(3)) THEN
      IPRO(JL,JLEV)=2
    ELSEIF(PRPRES5(JL,JLEV) >= ZP(4)) THEN
      IPRO(JL,JLEV)=3
    ELSEIF(PRPRES5(JL,JLEV) >= ZP(5)) THEN
      IPRO(JL,JLEV)=4
    ELSEIF(PRPRES5(JL,JLEV) >= ZP(6)) THEN
      IPRO(JL,JLEV)=5
    ELSEIF(PRPRES5(JL,JLEV) >= ZP(7)) THEN
      IPRO(JL,JLEV)=6
    ELSEIF(PRPRES5(JL,JLEV) >= ZP(8)) THEN
      IPRO(JL,JLEV)=7
    ELSEIF(PRPRES5(JL,JLEV) >= ZP(9)) THEN
      IPRO(JL,JLEV)=8
    ELSE
      IPRO(JL,JLEV)=9
    ENDIF
  ENDDO
ENDDO

ZROG=RD/RG
DO JLEV=KLOLEV,KLEVP
  DO JL=KSTART,KPROF
    IPR=IPRO(JL,JLEV)
    ZSTZ=0.0_JPRB
    ZSTZ=ZSTZ+RG*PSTFI(JL,JLEV)
    PSTFI(JL,JLEV)=0.0_JPRB
    IF(ZDTDZ(IPR) /= 0.0_JPRB) THEN
      ZSTZ=ZSTZ+ZDTDZ(IPR)*PSTT(JL,JLEV)
      PSTT(JL,JLEV)=0.0_JPRB
      PRPRES(JL,JLEV)=PRPRES(JL,JLEV)+ZT(IPR)*ZIDTDZ(IPR)&
       & *ZIP(IPR)*(-ZDTDZ(IPR)*ZROG)&
       & *(PRPRES5(JL,JLEV)*ZIP(IPR))**(-ZDTDZ(IPR)*ZROG-1.0_JPRB)&
       & *ZSTZ  
    ELSE
      PLNPRES(JL,JLEV)=PLNPRES(JL,JLEV)-ZT(IPR)*ZROG*ZSTZ
      PSTT(JL,JLEV)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PPSTAAD',1,ZHOOK_HANDLE)
END SUBROUTINE PPSTAAD
