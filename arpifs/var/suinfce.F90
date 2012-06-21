SUBROUTINE SUINFCE

!**** *SUINFCE*  - Initializes the first guess error.
!****            - ECMWF version.

!     Purpose.
!     --------
!           Initializes the first guess error.
!           - ECMWF version.

!**   Interface.
!     ----------
!        CALL SUINFCE

!     Method.
!     -------
!        Errors are read, interpolated and modified.
!        Errors for specific humidity are calculated assuming a
!        simple error in relative humidity.

!     Externals.
!     ----------   
!                  INQGRIB -Determine forecast error grid parameters
!                  READGRIB-Read the forecast errors
!                  SUHICEE -interpolate the errors in the horizontal
!                  SUVIFCE -interpolate the errors to model levels
!                  SUMDFCE -Calculate horizontal pattern of bg error
!                  SUPRFFCE-Calculate global mean profile of bg error
!                  STEPO  - transform the first guess to grid points and
!                           compute forecast errors for specific humidity

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mike Fisher ECMWF

!     Modifications.
!     --------------
!        Original   : 96-04-17
!        L.Isaksen  : 96-05-05  Adapted for Message Passing
!        Mike Fisher: 96-08-01  Introduced LRDQERR and L3DBGERR
!        E. Holm    : 97-11-28  Included ozone
!        E.Andersson: 99-08-18  Use yomgrb grib codes
!        Mike Fisher: 00-10-26  Removed PFIELD argument.
!        Mike Fisher: 00-10-26  Allocation of FCEBUF removed to SUALGES.
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud   : 03-08-01  GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : NPROC    ,LELAM,  LSPRT
USE YOMLUN   , ONLY : NULOUT
USE YOMJG    , ONLY : L3DBGERR ,LCFCE    ,LRDQERR  ,&
 & FCEMN    ,NOFCEF  
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY :    VBH      ,VAH      ,NGPTOT
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBZ   ,NFCEBQ   ,&
 & NFCEBTU  ,NFCEBD   ,NFCEBO3  ,NFCEBSPU ,FCEBUF  
USE YOMCST   , ONLY : RPI      ,RG
USE YOMMP    , ONLY : MYPROC
USE YOMGC    , ONLY : GELAM    ,GELAT
USE YOMGRB   , ONLY : NGRBVO   ,NGRBU    ,NGRBGH   ,NGRBQ    ,NGRB21   ,NGRB22   ,NGRB23   ,&
 & NGRBO3  
USE YOMSP    , ONLY : SP7SP
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JPMAXLAT
INTEGER(KIND=JPIM) :: JPMAXLEV
INTEGER(KIND=JPIM) :: JPMAXVAR

PARAMETER (JPMAXLAT=500,JPMAXLEV=100,JPMAXVAR=20)

INTEGER(KIND=JPIM) :: IDATE, ITIME, INROWS, INVARS, ILEVTYP
INTEGER(KIND=JPIM) :: ILONE(JPMAXLAT)
INTEGER(KIND=JPIM) :: IFIELDS(JPMAXVAR), INLEVS(JPMAXVAR)

REAL(KIND=JPRB) :: ZLATE(JPMAXLAT), ZLON0E(JPMAXLAT), ZDLONE(JPMAXLAT)
REAL(KIND=JPRB) :: ZA(JPMAXLEV,JPMAXVAR), ZB(JPMAXLEV,JPMAXVAR)
REAL(KIND=JPRB) :: ZFIELD(NGPTOT)

REAL(KIND=JPRB), ALLOCATABLE :: ZEGRID(:,:), ZIGRID(:,:), ZPRSFI(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVALH(:,:), ZVALM(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPRSHO(:,:), ZPRSFO(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLATM(:), ZLONM(:)

REAL(KIND=JPRB) :: ZFCE(NPROMA,NOFCEF)

CHARACTER (7) :: CLFILE='errgrib'

INTEGER(KIND=JPIM) :: IENDC, IFLDOFF, &
 & INFLDS, INPTE, INPTM, IOFF, IOMASTER, IPCT, &
 & ISTC, J, JK, JKGLO, JLEV, JVAR  

LOGICAL :: LLDIV, LLFIRST, LLLNSPU, LLO3,&
 & LLQ, LLTU, LLU, LLVORT, LLFILLED, LLSPRT  
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "abor1.intfb.h"
#include "commfce1.intfb.h"
#include "commfce2.intfb.h"
#include "esperee.intfb.h"
#include "gppre.intfb.h"
#include "inqgrib.intfb.h"
#include "readgrib.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "speree.intfb.h"
#include "stepo.intfb.h"
#include "suhifce.intfb.h"
#include "sumdfce.intfb.h"
#include "suprffce.intfb.h"
#include "suvifce.intfb.h"

!     ------------------------------------------------------------------

!       0.    Only IOMASTER READS the files, the other PE's get the
!             data via message passing

IF (LHOOK) CALL DR_HOOK('SUINFCE',0,ZHOOK_HANDLE)
IOMASTER=1
IF (MYPROC == IOMASTER) THEN
!       1.    Determine the forecast grid parameters

  CALL INQGRIB(CLFILE,IDATE,ITIME,INROWS,ILONE,ZLON0E,ZLATE,&
   & INVARS,IFIELDS,ILEVTYP,INLEVS,ZA,ZB)  

ENDIF
CALL COMMFCE1(IDATE,ITIME,INROWS,INVARS,ILEVTYP,ILONE,IFIELDS,&
 & INLEVS,ZLON0E,ZLATE,ZA,ZB,JPMAXLAT,JPMAXVAR,&
 & JPMAXLEV)  

ZDLONE(1:INROWS) = 2.0_JPRB * RPI / ILONE(1:INROWS)

!       1.5   Test which fields are in the file

LLVORT = ANY(IFIELDS(1:INVARS) == NGRBVO)
LLU    = ANY(IFIELDS(1:INVARS) == NGRBU)
LLQ    = ANY(IFIELDS(1:INVARS) == NGRBQ)
LLTU   = ANY(IFIELDS(1:INVARS) == NGRB21)
LLLNSPU= ANY(IFIELDS(1:INVARS) == NGRB22)
LLDIV  = ANY(IFIELDS(1:INVARS) == NGRB23)
LLO3   = ANY(IFIELDS(1:INVARS) == NGRBO3)

IF (.NOT.(LLU.OR.LLVORT )) THEN
  WRITE (NULOUT,&
   & '('' BACKGROUND ERROR FILE MUST CONTAIN '''    //&
   & ''' WIND OR VORTICITY'')')  
  CALL ABOR1 ('MISSING BACKGROUND ERROR FIELDS')
ENDIF

INPTE = SUM(ILONE(1:INROWS))
INFLDS = SUM(INLEVS(1:INVARS))

ALLOCATE (ZEGRID(INPTE,INFLDS))

IF (MYPROC == IOMASTER) THEN

!       2.    Read the forecast errors

  CALL READGRIB(CLFILE,INVARS,IFIELDS,INLEVS,ZA,ZB,ZEGRID)

ENDIF
IF (NPROC>1) CALL COMMFCE2(ZEGRID,INPTE,INFLDS)

!     3.    Interpolate in the horizontal

INPTM = NGPTOT

ALLOCATE (ZLATM(INPTM),ZLONM(INPTM),ZIGRID(INPTM,INFLDS))

DO J=1,NGPTOT
  ZLONM(J)=GELAM(J)
  ZLATM(J)=GELAT(J)
ENDDO

CALL SUHIFCE(ZLON0E,ZDLONE,ZLATE,INROWS,ILONE,ZLONM,ZLATM,INPTM,&
 & INPTE,INFLDS,ZEGRID,ZIGRID)  

DEALLOCATE (ZEGRID,ZLONM,ZLATM)

!*    4.     Interpolate forecast error variances in the vertical and
!            store in the forecast error buffer

ALLOCATE (ZVALM (NPROMA,NFLEVG))
ALLOCATE (ZPRSFO(NPROMA,NFLEVG))
ALLOCATE (ZPRSHO(NPROMA,0:NFLEVG))

IF(LELAM) THEN
  CALL ESPEREE(1,1,SP7SP,ZFIELD)
ELSE
  CALL SPEREE(1,1,SP7SP,ZFIELD)
ENDIF

LLFIRST = .TRUE.

VARIABLE_LOOP : DO JVAR=1,INVARS
  IFLDOFF = SUM(INLEVS(1:JVAR-1))

!     ------------------------------------------------------------------

!*    5.    Identify field
!           --------------

  IF (IFIELDS(JVAR) == NGRBU ) THEN
    IF (LLVORT) CYCLE VARIABLE_LOOP  ! take vorticity if available
    IOFF = NFCEBVO
  ELSEIF (IFIELDS(JVAR) == NGRBVO) THEN
    IOFF = NFCEBVO
  ELSEIF (IFIELDS(JVAR) == NGRB23) THEN
    IOFF = NFCEBD
  ELSEIF (IFIELDS(JVAR) == NGRBGH) THEN
    CYCLE VARIABLE_LOOP
  ELSEIF (IFIELDS(JVAR) == NGRBQ) THEN
    IF (.NOT.LRDQERR) CYCLE VARIABLE_LOOP
    IOFF = NFCEBQ
  ELSEIF (IFIELDS(JVAR) == NGRB21) THEN
    IOFF = NFCEBTU
  ELSEIF (IFIELDS(JVAR) == NGRBO3) THEN
    IF (.NOT.YO3%LSPJB) CYCLE VARIABLE_LOOP
    IOFF = NFCEBO3
  ELSEIF (IFIELDS(JVAR) == NGRB22) THEN
    IOFF = NFCEBSPU
  ELSE
    WRITE(NULOUT,&
     & '('' INVALID VARIABLE FOUND ON FORECAST ERROR FILE'',&
     & '' - SUBROUTINE *SUINFCE*  CODE '',I4)') IFIELDS(JVAR)  
    CYCLE VARIABLE_LOOP
  ENDIF

  ALLOCATE (ZPRSFI(NPROMA,  INLEVS(JVAR)))
  ALLOCATE (ZVALH (NPROMA,0:INLEVS(JVAR)))

  LLFILLED=FCEBUF%LFILLED

  IPCT=1
  MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
    ISTC=1
    IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
    IF(.NOT.LLFIRST) THEN
      IF(LLFILLED) THEN
        CALL SC2RDG(FCEBUF,IPCT,JKGLO,ISTC,IENDC,ZFCE)
      ENDIF
    ELSE
      ZFCE(:,:) = 0.0_JPRB
    ENDIF

!     5.2   Interpolate in the vertical  (Message Passing)

    IF (INLEVS(JVAR) /= 1) THEN
      
      DO JK=ISTC,IENDC
        ZPRSHO(JK,NFLEVG)= EXP(ZFIELD(JKGLO-1+JK))
      ENDDO

      CALL GPPRE(NPROMA,ISTC,IENDC,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)
      
      DO JLEV=1,INLEVS(JVAR)
        DO JK=ISTC,IENDC
          ZPRSFI(JK,JLEV) =  ZA(JLEV,JVAR)+ ZPRSHO(JK,NFLEVG)*ZB(JLEV,JVAR)
          ZVALH (JK,JLEV) = ZIGRID(JKGLO-1+JK,JLEV+IFLDOFF)
        ENDDO
      ENDDO

      ZVALH(ISTC:IENDC,0) = ZVALH(ISTC:IENDC,1)

      IF (ISTC /= 1) THEN
        WRITE (NULOUT,*) 'SUINFCE calls SUVIFCE with ISTC /= 1'
        CALL ABOR1 ('SUINFCE calls SUVIFCE with ISTC /= 1')
      ENDIF
      
      CALL SUVIFCE (ZVALH,ZPRSFI,NPROMA,IENDC-ISTC+1,&
       & INLEVS(JVAR),ZVALM,ZPRSFO,NFLEVG)  
      
      DO JLEV=1,NFLEVG
        DO JK=ISTC,IENDC
          ZFCE(JK,IOFF+JLEV) = ZVALM(JK,JLEV)
        ENDDO
      ENDDO

!     5.3   Don't interpolate single level data

    ELSE
      DO JK=ISTC,IENDC
        ZFCE(JK,IOFF+1) = ZIGRID(JKGLO-1+JK,IFLDOFF+1)
      ENDDO
    ENDIF

!     IN THE CASE OF HEIGHT CONVERT FROM HEIGHT TO GEOPOTENTIAL

    IF (IOFF == NFCEBZ) THEN
      DO JLEV=1,NFLEVG
        DO JK=ISTC,IENDC
          ZFCE(JK,IOFF+JLEV) = ZFCE(JK,IOFF+JLEV)*RG
        ENDDO
      ENDDO
    ENDIF

!     IN THE CASE OF WIND, CALCULATE APPROPRIATE VORTICITY ERRORS

    IF (IOFF == NFCEBVO .AND. .NOT.LLVORT) THEN
      DO JLEV=1,NFLEVG
        DO JK=ISTC,IENDC
          ZFCE(JK,IOFF +JLEV) = ZFCE(JK,IOFF+JLEV)&
           & *FCEMN%VO(JLEV)/FCEMN%U(JLEV)  
        ENDDO
      ENDDO
    ENDIF

!     CALCULATE APPROPRIATE DIVERGENCE ERRORS IF NOT AVAILABLE

    IF (LLFIRST .AND. .NOT.LLDIV) THEN
      DO JLEV=1,NFLEVG
        DO JK=ISTC,IENDC
          ZFCE(JK,NFCEBD+JLEV) = FCEMN%D(JLEV)
        ENDDO
      ENDDO
    ENDIF

!     CALCULATE UNBALANCED TEMPERATURE IF NOT AVAILABLE

    IF (LLFIRST .AND. .NOT.LLTU) THEN
      DO JLEV=1,NFLEVG
        DO JK=ISTC,IENDC
          ZFCE(JK,NFCEBTU+JLEV) = FCEMN%TU(JLEV)
        ENDDO
      ENDDO
    ENDIF

!     CALCULATE UNBALANCED OZONE IF NOT AVAILABLE

    IF (LLFIRST .AND. .NOT.LLO3.AND. YO3%LACTIVE) THEN
      DO JLEV=1,NFLEVG
        DO JK=ISTC,IENDC
          ZFCE(JK,NFCEBO3+JLEV) = FCEMN%O3(JLEV)
        ENDDO
      ENDDO
    ENDIF

!     CALCULATE UNBALANCED LNSP IF NOT AVAILABLE
    
    IF (LLFIRST .AND. .NOT.LLLNSPU) THEN
      DO JK=ISTC,IENDC
        ZFCE(JK,NFCEBSPU+1) = FCEMN%PSU
      ENDDO
    ENDIF
!     ------------------------------------------------------------------

!*    7.    SAVE THE INTERPOLATED VALUES IN FCEBUF  (Message Passing)
!           ---------------------------------------------------------

    CALL SC2WRG(FCEBUF,IPCT,JKGLO,ISTC,IENDC,ZFCE)
    
  ENDDO MESSP_LOOP

  DEALLOCATE (ZVALH)
  DEALLOCATE (ZPRSFI)

  LLFIRST = .FALSE.
ENDDO VARIABLE_LOOP

!     ------------------------------------------------------------------

DEALLOCATE (ZIGRID)
DEALLOCATE (ZVALM)
DEALLOCATE (ZPRSFO)
DEALLOCATE (ZPRSHO)

!*    7.     Generate Q forecast errors

IF (.NOT.(LLQ.AND.LRDQERR)) THEN
  IF (LRDQERR) THEN
    WRITE(NULOUT,&
     & '(/'' WARNING: LRDQERR=.TRUE. BUT FC ERROR FILE DOES NOT '//&
     & 'CONTAIN Q ERRORS''/'//&
     & '''          BACKGROUND ERRORS FOR Q WILL BE '//&
     & 'CALCULATED FROM Q FIELD''/)')  
    LRDQERR = .FALSE.
  ENDIF
  NSTEP=-999
  LLSPRT=LSPRT
  WRITE(NULOUT,'(/'' SUINFCE WARNING: LSPRT TEMPORARILY SET TO .FALSE.' //&
    & ' FOR READING OF BACKGROUND ERRORS''/)')
  LSPRT=.FALSE.
  CALL STEPO('0IB00Z000')
  LSPRT = LLSPRT
ENDIF

!*    8.  Calculate Horizontal Pattern or Vertical Profile of bg error

IF (LCFCE .OR. .NOT.L3DBGERR) THEN
  CALL SUMDFCE
ELSE
  CALL SUPRFFCE
ENDIF

!*    9.  Apply map factor to U and V and do separation

CALL STEPO('00000Y000')
IF (LHOOK) CALL DR_HOOK('SUINFCE',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE SUINFCE
