SUBROUTINE COPYGOM5T0

!     *COPYGOM5T0* - Copy model variables at obs points .

!     Purpose : Copy model equivalents from 5 arrays to 0 arrays
!     ---------

!     Interface : CALL COPYGOM5T0
!     -----------

!     Explicit arguments :  None
!     -------------------- 

!     Implicit arguments : 
!     --------------------
!         Input : GOMU5, GOMV5, etc arrays in common YOMMVO
!        Output : GOMU, GOMV, etc arrays in common YOMMVO

!     Externals : None. Called from CNT4AD.
!     -----------

!     Method : 
!     --------

!     Author : Mats Hamrud *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     97-02-25 Original
!    ERIK ANDERSSON 97-11-14: GOM-variables more flexible
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB    ,JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMVO   , ONLY :&
 & GOMU     ,GOMV     ,GOMT     ,GOMQ     ,&
 & GOMO3    ,GOMCLW   ,GOMCIW   ,GOMCC    ,&
 & GOMU5    ,GOMV5    ,GOMT5    ,GOMQ5    ,&
 & GOMO35   ,GOMCLW5  ,GOMCIW5  ,GOMCC5   ,&
 & GOSP     ,GOSTS    ,&
 & GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,GOSP5    ,&
 & GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,&
 & GSMU     ,GSMV     ,GSMT     ,GSMQ     ,&
 & GSMO3    ,GSMCLW   ,GSMCIW   ,GSMCC    ,&
 & GSMU5    ,GSMV5    ,GSMT5    ,GSMQ5    ,&
 & GSMO35   ,GSMCLW5  ,GSMCIW5  ,GSMCC5   ,&
 & GSSP     ,GSSTS    ,&
 & GSSWS    ,GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,&
 & GSSVL    ,GSSP5    ,GSSTS5   ,GSSWS5   ,GSSSN5   ,&
 & GSSZ05   ,GSSWL5   ,GSSUL5   ,GSSVL5   ,GSCU     ,&
 & GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,GSCTS    ,&
 & GSCZ0    ,GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,&
 & GSCPS5   ,GSCTS5   ,GSCZ05   ,&
 & LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,&
 & LGOMO3   ,LGOMCLW  ,LGOMCIW  ,LGOMCC   ,&
 & LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,&
 & LGSMO3   ,LGSMCLW  ,LGSMCIW  ,LGSMCC     
USE YOMDIMO  , ONLY : NOBNTV   ,NOBTOV   ,NOBSCA
USE YOMDIM   , ONLY : NFLEVG

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JB,JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!           1. Copy model variables for conventional obs operators
IF (LHOOK) CALL DR_HOOK('COPYGOM5T0',0,ZHOOK_HANDLE)
CALL GSTATS(1224,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JB,JL)
DO JB=1,NOBNTV
  DO JL=1,NFLEVG
    IF(LGOMU) GOMU(JL,JB) = GOMU5(JL,JB)
    IF(LGOMV) GOMV(JL,JB) = GOMV5(JL,JB)
    IF(LGOMT) GOMT(JL,JB) = GOMT5(JL,JB)
    IF(LGOMQ) GOMQ(JL,JB) = GOMQ5(JL,JB)
    IF(LGOMO3) GOMO3(JL,JB) = GOMO35(JL,JB)
    IF(LGOMCLW) GOMCLW(JL,JB) = GOMCLW5(JL,JB)
    IF(LGOMCIW) GOMCIW(JL,JB) = GOMCIW5(JL,JB)
    IF(LGOMCC) GOMCC(JL,JB) = GOMCC5(JL,JB)
  ENDDO
  GOSP(JB) = GOSP5(JB)
  GOSTS(JB) = GOSTS5(JB)
  GOSWS(JB) = GOSWS5(JB)
  GOSSN(JB) = GOSSN5(JB)
  GOSZ0(JB) = GOSZ05(JB)
  GOSWL(JB) = GOSWL5(JB)
ENDDO
!$OMP END PARALLEL DO

!           Copy model variables for SATEM/TOVS obs operators

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JB,JL)
DO JB=1,NOBTOV
  DO JL=1,NFLEVG
    IF(LGSMU) GSMU(JL,JB) = GSMU5(JL,JB)
    IF(LGSMV) GSMV(JL,JB) = GSMV5(JL,JB)
    IF(LGSMT) GSMT(JL,JB) = GSMT5(JL,JB)
    IF(LGSMQ) GSMQ(JL,JB) = GSMQ5(JL,JB)
    IF(LGSMO3) GSMO3(JL,JB) = GSMO35(JL,JB)
    IF(LGSMCLW) GSMCLW(JL,JB) = GSMCLW5(JL,JB)
    IF(LGSMCIW) GSMCIW(JL,JB) = GSMCIW5(JL,JB)
    IF(LGSMCC) GSMCC(JL,JB) = GSMCC5(JL,JB)
  ENDDO
  IF(.NOT.LGSMU) GSSUL(JB) = GSSUL5(JB)
  IF(.NOT.LGSMV) GSSVL(JB) = GSSVL5(JB)
  GSSP(JB) = GSSP5(JB)
  GSSTS(JB) = GSSTS5(JB)
  GSSWS(JB) = GSSWS5(JB)
  GSSSN(JB) = GSSSN5(JB)
  GSSZ0(JB) = GSSZ05(JB)
  GSSWL(JB) = GSSWL5(JB)
ENDDO
!$OMP END PARALLEL DO

!         Copy model variables for Scatterometer obs operators

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JB)
DO JB=1,NOBSCA
  GSCU(JB) = GSCU5(JB)
  GSCV(JB) = GSCV5(JB)
  GSCT(JB) = GSCT5(JB)
  GSCQ(JB) = GSCQ5(JB)
  GSCPS(JB) = GSCPS5(JB)
  GSCTS(JB) = GSCTS5(JB)
  GSCZ0(JB) = GSCZ05(JB)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1224,1)

IF (LHOOK) CALL DR_HOOK('COPYGOM5T0',1,ZHOOK_HANDLE)
END SUBROUTINE COPYGOM5T0
