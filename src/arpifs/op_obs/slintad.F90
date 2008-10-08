SUBROUTINE SLINTAD(&
 & KSTOSQN,KENOSQN,KPROMB,KIBUFP1,KASLB1,&
 & PLAT,PLON,POBB1,PSL)  

!**** *SLINTAD* - Horizontal interpolation of the model variables
!****             from grid points to observation points by using semi-
!****             lagrangian interpolation routunes (adjoint)

!     Purpose.
!     -------
!           Feeding the tables GOMMV,GOSMV,GSMMV,GSSMV,GSCMV with the model
!     variables at the observation points, from the model variables in
!     grid points. These tables are containing the quantity called Xmvo
!     in the scientific documentation.

!**   Interface.
!**   ---------
!**      CALL SLINTAD(..)
!**   where: KSTOSQN  = STARTING OBS. NUMBER
!**          KENOSQN  = ENDING OBS. NUMBER
!**          KIBUFP1  = S/L BUFFERS TABLE
!**          POBB1    = S/L BUFFER 

!**   Externals
!     ---------
!        LASCAW - PREPARE INTERPOLATION
!        LAIDLIAD - 4 POINT INTERPOLATION (ADJOINT)
!        LAIDDIAD - 12 POINT INTERPOLATION (ADJOINT)

!     Author: Drasko Vasiljevic
!     Date  : 92-05-19

!     Modifications
!     -------------
!     92-12-01 J-N.Thepaut : change of name conventions.
!              F.Bouttier  : adjoint of Canari case
!     94-02-20 K.Yessad    : change of numbering for switch IWIS.
!     95-09-20 H.Jarvinen  : New CMA file format
!     96-12    V.Casse     : convert u and v in geographical axes
!     97-11-17 E.Andersson : Introduce CIW and O3
!     97-12-01 F.Veerse    : quick dirty fix for idlx bug
!     97-03-15 R. Randriamampianina : ALADIN 3DVAR
!     98-05-27 M. Siroka   : correction in calling ELASCAW
!     98-07-31 K. YESSAD   : removal of useless seq 2.02 and arg ZIL in LASCAW.
!     99-06-23 A. Horanyi  : correcting the call of ELASCAW (removing ZIL) 
!     03-05-15 C. Fischer  : add arg in call to elascaw (usual monkey business)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     2004-Nov F. Vana     : update of arguments of (E)LASCAW
!     09-Jan-2007 F. Vana  : arguments update for ELASCAW
!     28-Aug-2007 F. Vana  : update of arguments of (E)LASCAW
!     07-Nov-2007 J. Masek : update of arguments of (E)LASCAW
!     20-Aug-2008 F. Vana  : Weights driven interpolation.
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,&
 & NFLEVG   ,NDGSAH   ,NDGENH   ,NDGUNG   ,NDGUXG   ,&
 & NDLUNG   ,NDLUXG  
USE YOMLUN   , ONLY :    NULERR
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LRPLANE
USE YOMGEM   , ONLY : NLOENG   ,R4JP
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDOBB1
USE YOMOBS   , ONLY : NOBSHOR
USE YOMMP    , ONLY : NSLONL   ,NSLOFF   ,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
USE GOMS_MIX     , ONLY : NGOMGFL

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
INTEGER(KIND=JPIM)               :: KSTOSQN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KENOSQN ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBUFP1(NDGSAH:NDGENH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB,1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB,1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POBB1(KASLB1,NFLDOBB1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSL((3+NGOMGFL)*NFLEVG+6,KPROMB) 

!    -------------------------------------------------------------------

REAL(KIND=JPRB) ::    ZLSDEPI(NDGSAH:NDGENH)
REAL(KIND=JPRB) ::    ZLEV(KPROMB,1)
REAL(KIND=JPRB) ::    ZDSLAT(KPROMB,    1)
REAL(KIND=JPRB) ::    ZCSLA (KPROMB,    1,2:4)
REAL(KIND=JPRB) ::    ZDSLON(KPROMB,    1,0:3)
REAL(KIND=JPRB) ::    ZCSLO (KPROMB,    1,3,2)
INTEGER(KIND=JPIM) :: IL0S  (KPROMB,    1,0:3)
INTEGER(KIND=JPIM) :: ILH0  (KPROMB,1,0:3), ILEV  (KPROMB,1)
INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)
!CC REAL(KIND=JPRB) ::    ZDVER (KPROMB,1)
INTEGER(KIND=JPIM) :: IL0ULI(KPROMB,2,2)   ,IL0UDI(KPROMB,0:3,0:3)
INTEGER(KIND=JPIM) :: ITRANS(0:KASLB1)
INTEGER(KIND=JPIM) :: IDEP(KPROMB,NFLEVG)

INTEGER(KIND=JPIM) :: IEND, IFIELDS, IFLDN, IFLDX,&
 & IGLGLO, IHOR, IHVI, ILFB, ILSB, IST, IWIS, &
 & J, J1, JGL, JL, JLAT  

REAL(KIND=JPRB) :: ZDEPI, ZPIS2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! unused arguments in call to LASCAW/ELASCAW
! a) input - array dimensions contracted
INTEGER(KIND=JPIM) :: IUN_VAUTF(1)
REAL(KIND=JPRB) :: ZUN_SLD1(1)
REAL(KIND=JPRB) :: ZUN_SLD2(1)
REAL(KIND=JPRB) :: ZUN_SLD3(1)
REAL(KIND=JPRB) :: ZUN_SLDW(1)
REAL(KIND=JPRB) :: ZUN_VETAF(1)
REAL(KIND=JPRB) :: ZUN_VETAH(1)
REAL(KIND=JPRB) :: ZUN_VCUICO(1)
REAL(KIND=JPRB) :: ZUN_VSLD(1)
REAL(KIND=JPRB) :: ZUN_VSLDW(1)
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
! b) output - array dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_CLASLD(KPROMB,1,3)
REAL(KIND=JPRB) :: ZUN_CLOSLD(KPROMB,1,3,2)
REAL(KIND=JPRB) :: ZUN_DVER(KPROMB,1)
REAL(KIND=JPRB) :: ZUN_VINTW(KPROMB,1,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(KPROMB,1,3)
REAL(KIND=JPRB) :: ZUN_VINTWS(KPROMB,1,1:4)
REAL(KIND=JPRB) :: ZUN_VDERW(KPROMB,1,0,0)  ! case KHVI=0
REAL(KIND=JPRB) :: ZUN_HVW(KPROMB,1,0)      ! case KHVI=0

LOGICAL         :: LLSLHD,LLSLHDQUAD

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elascaw.intfb.h"
#include "laiddiobsad.intfb.h"
#include "laidliobsad.intfb.h"
#include "lascaw.intfb.h"

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLINTAD',0,ZHOOK_HANDLE)

!    -------------------------------------------------------------------
!*       1. INTERPOLATION AT OBS. POINTS
!           ----------------------------

!*          1.2   INTERPOLATION

!*          1.2.1  PRESET:

CALL GSTATS(1869,0)
IWIS = NOBSHOR
IF ( IWIS /= 201.AND. IWIS /= 203 ) THEN
  CALL ABOR1('SLINTAD: UNKNOWN INTERPOL. NO:')
ENDIF
IFLDN = 1
IFLDX = NFLDOBB1
IHOR = 0
IHVI = 0
ZDEPI=2.0_JPRB*RPI
ZPIS2=0.5_JPRB*RPI

DO JGL = MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

DO JLAT=MAX(NDGSAH,LBOUND(NSLOFF,1)),MIN(NDGENH,UBOUND(NSLOFF,1))
  ISTALAT(JLAT)=NSLOFF(JLAT)
ENDDO

ZLEV(:,:) = 0.0_JPRB

!*          1.2.2  INTERPOLATION/BUFFER PARAMETERS

! Switching off the SLHD related weights computation
LLSLHD=.FALSE.
LLSLHDQUAD=.FALSE.

IF (LRPLANE) THEN
  CALL ELASCAW(KASLB1,KPROMB,1,KPROMB,1,1,NDGSAH,NDGENH,&
   & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & IFLDN,IFLDX,ISTALAT,IWIS,IHOR,IHVI,&
   & LLSLHD,LLSLHDQUAD,&
   & PLON,PLAT,ZLEV,&
   & ZUN_VETAF,ZUN_VETAH,IUN_VAUTF,&
   & ZUN_VCUICO,ZUN_VSLD,ZUN_VSLDW,1,1.0_JPRB,ZUN_KAPPA,&
   & ZDSLAT,ZCSLA,ZUN_CLASLD,ZDSLON,ZCSLO,ZUN_CLOSLD,&
   & IL0S,ILH0,ILEV,&
   & ZUN_DVER,ZUN_VINTW,ZUN_VINTWSLD,ZUN_VINTWS,&
   & ZUN_VDERW,ZUN_HVW,IDEP,'ELASCAW')  
ELSE
  CALL LASCAW(KASLB1,KPROMB,1,KPROMB,1,1,NDGSAH,NDGENH,&
   & IFLDN,IFLDX,ISTALAT,IWIS,IHOR,IHVI,&
   & LLSLHD,LLSLHDQUAD,&
   & R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),&
   & RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,ZUN_SLDW,&
   & PLON,PLAT,ZLEV,&
   & ZUN_VETAF,ZUN_VETAH,IUN_VAUTF,&
   & ZUN_VCUICO,ZUN_VSLD,ZUN_VSLDW,1,1.0_JPRB,ZUN_KAPPA,&
   & ZDSLAT,ZCSLA,ZUN_CLASLD,ZDSLON,ZCSLO,ZUN_CLOSLD,&
   & IL0S,ILH0,ILEV,&
   & ZUN_DVER,ZUN_VINTW,ZUN_VINTWSLD,ZUN_VINTWS,&
   & ZUN_VDERW,ZUN_HVW)
ENDIF

DO J=0,KASLB1
  ITRANS(J)=J
ENDDO

ILSB=MAX(NDGSAG,MYFRSTACTLAT-NSLWIDE)-NFRSTLOFF
ILFB=MIN(NDGENG,MYLSTACTLAT +NSLWIDE)-NFRSTLOFF
DO JL=ILSB,ILFB
  IF (NLOENG(JL+NFRSTLOFF) == NSLONL(JL)) THEN
    IST =NSLOFF(JL)-1
    IEND=NSLOFF(JL)+NLOENG(JL+NFRSTLOFF)
    ITRANS(IST+1)=IEND
    ITRANS(IEND+1)=IST+2
    ITRANS(IEND+2)=IST+3
  ENDIF
ENDDO

IF( IWIS == 201) THEN
  DO J1 = 1 , KPROMB
    IL0ULI(J1,1,1) = ITRANS(IL0S(J1,1,1)+1)
    IL0ULI(J1,1,2) = ITRANS(IL0S(J1,1,1)+2)
    IL0ULI(J1,2,1) = ITRANS(IL0S(J1,1,2)+1)
    IL0ULI(J1,2,2) = ITRANS(IL0S(J1,1,2)+2)
  ENDDO
ELSEIF( IWIS == 203) THEN

  DO J1 = 1 , KPROMB
    IL0UDI(J1,0,0) = 0
    IL0UDI(J1,0,1) = ITRANS(IL0S(J1,1,0)+1)
    IL0UDI(J1,0,2) = ITRANS(IL0S(J1,1,0)+2)
    IL0UDI(J1,0,3) = 0
    IL0UDI(J1,1,0) = ITRANS(IL0S(J1,1,1)+0)
    IL0UDI(J1,1,1) = ITRANS(IL0S(J1,1,1)+1)
    IL0UDI(J1,1,2) = ITRANS(IL0S(J1,1,1)+2)
    IL0UDI(J1,1,3) = ITRANS(IL0S(J1,1,1)+3)
    IL0UDI(J1,2,0) = ITRANS(IL0S(J1,1,2)+0)
    IL0UDI(J1,2,1) = ITRANS(IL0S(J1,1,2)+1)
    IL0UDI(J1,2,2) = ITRANS(IL0S(J1,1,2)+2)
    IL0UDI(J1,2,3) = ITRANS(IL0S(J1,1,2)+3)
    IL0UDI(J1,3,0) = 0
    IL0UDI(J1,3,1) = ITRANS(IL0S(J1,1,3)+1)
    IL0UDI(J1,3,2) = ITRANS(IL0S(J1,1,3)+2)
    IL0UDI(J1,3,3) = 0
  ENDDO

ENDIF
CALL GSTATS(1869,1)

!*          1.3    UPPER-AIR FIELDS INTERPOLATION+PS

IFIELDS = (3+NGOMGFL)*NFLEVG+1
IF(IWIS == 201)         THEN
  CALL LAIDLIOBSAD(KASLB1,KPROMB,1,KPROMB,IFIELDS,&
   & IFLDN,IFLDX,&
   & ZDSLAT(:,1),ZDSLON(1,1,1),IL0ULI,&
   & POBB1,PSL)  
ELSEIF(IWIS == 203)    THEN
  CALL LAIDDIOBSAD(KASLB1,KPROMB,1,KPROMB,IFIELDS,&
   & IFLDN,IFLDX,&
   & ZCSLA,ZDSLON,ZCSLO,IL0UDI,&
   & POBB1,PSL)  
ELSE
  WRITE(UNIT=NULERR,FMT='('' *** ERROR IN SLINTAD'')')
  WRITE(UNIT=NULERR,FMT='('' UNKNOWN INERPOLATION NO.: '',I10)')IWIS
  CALL ABOR1('SLINTAD:')
ENDIF

!*          1.4    SURFACE FIELDS INTERPOLATION

!*          1.4.1  RESET INTERPOLATION

!CC      IF (IWIS.EQ.203) THEN
!CC        IFLDN = 1
!CC        IFLDX = NFLDOBB1
!CC        IWIS  = 201
!CC        IHOR  = 0
!CC        ZIS2  = 0.5*RPI
!CC        ZPI2  = 2.*RPI

!CC       IF (LRPLANE) THEN
!CC         CALL ELASCAW(KASLB1,KPROMB,1,KPROMB,NFLEVG,NDGSAH,NDGENH,
!CC     &     NDLUNG,NDLUXG,NDGUNG,NDGUXG,     
!CC     &     IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
!CC     &     R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),
!CC     &     RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),
!CC     &     PLON,PLAT,ZLEV,
!CC     &     ZDUM1,ZDUM1BIS,IDUM1,ZDUM2,1,1.,
!CC     &     ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
!CC     &     ZDVER,ZDUM3,ZDUM5,ZDUM6,IDEP,'ELASCAW')
!CC
!CC        ELSE  

!CC          CALL LASCAW(KASLB1,KPROMB,1,KPROMB,1,NFLEVG,NDGSAH,NDGENH,
!CC     .     IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
!CC     .     R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),
!CC     .     RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),
!CC     .     PLON,PLAT,ZLEV,
!CC     .     ZDUM1,ZDUM1BIS,IDUM1,ZDUM2,1,1.,
!CC     .     ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
!CC     .     ZDVER,ZDUM3,ZDUM3,ZDUM5,ZDUM6)
!CC        ENDIF

!CC        DO J1 = 1 , KPROMB
!CC          ZDSLAT(J1,1) = ZDULAT(J1,   1)
!CC          DO J31 = 2 , 4
!CC            ZCSLA (J1,1,J31) = ZCULA (J1,1,J31)
!CC          ENDDO
!CC          DO J32 = 0 , 3
!CC            ZDSLON(J1,1,J32) = ZDULON(J1,1,J32)
!CC            IL0S  (J1,1,J32) = IL0U  (J1,1,J32)
!CC          ENDDO
!CC        ENDDO
!CC      ENDIF

!*          1.4.2  SURFACE TEMPERATURE

!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1TS0,PSLTS)
!CC      ELSEIF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZCSLA,ZDSLON,IL0S,
!CC     2                 POBB1TS0,PSLTS)
!CC      ELSE
!CC         WRITE(UNIT=NULOUT,FMT='('' *** ERROR IN SLINTAD'')')
!CC         WRITE(UNIT=NULOUT,FMT='('' UNKNOWN INERPOLATION NO.: '',I10)')
!CC     1         IWIS
!CC         CALL ABOR1('SLINTAD:')
!CC      ENDIF

!*          1.4.3  SOIL WETNESS

!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1WS0,PSLWS)
!CC      ELSEIF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZCSLA,ZDSLON,IL0S,
!CC     2                 POBB1WS0,PSLWS)
!CC      ENDIF

!*          1.4.4  SNOW

!CC      IF(IWIS.EQ.201)         THEN
!CC        CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1SN0,PSLSN)
!CC      ELSEIF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZCSLA,ZDSLON,IL0S,
!CC     2                 POBB1SN0,PSLSN)
!CC      ENDIF

!*          1.4.5  ROUGHNESS LEN.

!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1Z00,PSLZ0)
!CC      ELSEIF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZCSLA,ZDSLON,IL0S,
!CC     2                 POBB1Z00,PSLZ0)
!CC      ENDIF

!*          1.4.6  SKIN RESERVOIR

!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1WL0,PSLWL)
!CC      ELSEIF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,
!CC     1                 ZCSLA,ZDSLON,IL0S,
!CC     2                 POBB1WL0,PSLWL)
!CC      ENDIF

!*          1.5    CONSTANT FIELDS (NOT DONE)

!*       1.7  CLOUD LIQUID WATER

!   *** WARNING - LAIDLIC HAS TO BE CALLED AFTER CALL TO LASCAW
!                 FOR LINEAR INTERPOLATION

!CC      IF(LGOMCLW .OR. LGSMCLW) CALL LAIDLICAD(
!CC     1              KASLB1,KPROMB,1,KPROMB,NFLEVG,
!CC     2              IFLDN,IFLDX,
!CC     3              ZDULAT,ZDSLON,IL0U(1,1,1),
!CC     4              POBB1LW0,PSLCLW)

!*       1.8  CLOUD ICE

!CC      IF(LGOMCIW .OR. LGSMCIW) CALL LAIDLICAD(
!CC     1              KASLB1,KPROMB,1,KPROMB,NFLEVG,
!CC     2              IFLDN,IFLDX,
!CC     3              ZDULAT,ZDSLON,IL0U(1,1,1),
!CC     4              POBB1LW0,PSLCLW)

!*          1.9  CLOUD COVER

!CC      IF(LGOMCC .OR. LGSMCC) CALL LAIDLICAD(
!CC     1             KASLB1,KPROMB,1,KPROMB,NFLEVG,
!CC     2             IFLDN,IFLDX,
!CC     3             ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
!CC     4             POBB1CC0,PSLCC)

!**---------------------------------------------------------------------
999 FORMAT(' *** ERROR IN SLINTAD *** UNKNOWN INTERPOL. NO.: ',I10)
!**---------------------------------------------------------------------

!   ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLINTAD',1,ZHOOK_HANDLE)
END SUBROUTINE SLINTAD
