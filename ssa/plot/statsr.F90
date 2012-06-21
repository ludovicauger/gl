SUBROUTINE STATSR(CD_NAME, PINCR, PTOL)

#include "tsmbkind.h"

USE COMRES   , ONLY : NDGL     ,NDLON    ,NLOEN    ,NLAT_PTR ,ARESOL
USE YOMARRAYS, ONLY : LSMASK   ,ALAT,LAKEMASK,LANAL_NMC
USE YOMSSA   , ONLY : L_SNOW_ANALYSIS,L_SST_ANALYSIS
use yomiod, only : nout


IMPLICIT NONE

character*(*), intent(in)  :: CD_NAME
REAL_B, intent(in)           :: PINCR(:)
REAL_B, intent(in), OPTIONAL :: PTOL

!**   SUBROUTINE STATSR - SURFACE ANALYSIS STATISTICS

!        D. VASILJEVIC     ECMWF     12/10/87
!        S. SAARINEN       ECMWF     19/12/95 (rewritten)

!**   PURPOSE
!     -------

!        STATISTICS

!**   INTERFACE
!     ---------

!        STATSR IS CALLED FROM SNOW ANALYSIS

!**   EXTERNALS
!     ---------

!        LOCATE - LOCATE MEMORY MANAGER SPACE

!*    HISTORY
!     -------

!-----------------------------------------------------------------------



! === END OF INTERFACE BLOCK ===
INTEGER_M :: JLAT, JLON
INTEGER_M :: ISUM, IROWMN, IROWMX
REAL_B :: ZRES
REAL_B :: ZLONV(1:NDLON)
REAL_B :: ZSUM, ZAVERG, ZSD, ZMAXCH, ZMAXVL, ZMINVL
REAL_B :: ZLONMX, ZLATMX, ZLONMN, ZLATMN
INTEGER_M :: IPOIMX, IPOIMN, I_GRID_CURLAT, I_GRID_PTR
REAL_B :: ZTOL, ZTMP
INTEGER_M :: i_gtol



!-----------------------------------------------------------------------

!        1.       SURFACE ANALYSIS STATISTICS
!                 ---------------------------


!*          1.0.1 PRESET STATISTICS VARIABLES

ISUM     =  0
ZSUM     =  _ZERO_
ZAVERG   =  _ZERO_
ZSD      =  _ZERO_
ZMAXCH   =  _ZERO_
ZMAXVL   =  _ZERO_
IROWMX   =  1
IPOIMX   =  1
ZMINVL   =  _ZERO_
IROWMN   =  1
IPOIMN   =  1
i_gtol   =  0
if (present(PTOL)) then
  ZTOL = abs(PTOL)
else
  ZTOL = 0
endif


!*          1.1   LOOP OVER MODEL LATITUDES

DO   JLAT  =    1     ,       NDGL
  I_GRID_CURLAT = NLAT_PTR(JLAT)

!*          1.2   ROW STATISTICS CALCULATION

  DO   JLON   =   1     ,     NLOEN(JLAT)
    I_GRID_PTR = I_GRID_CURLAT + JLON
    if (L_snow_analysis .and. .not. LSMASK(I_GRID_PTR)) CYCLE
    if (L_sst_analysis .and. LSMASK(I_GRID_PTR)) CYCLE
    if (CD_NAME == 'SST INCREMENT(LAKES)') then
      if(.not. LAKEMASK(I_GRID_PTR) .or. LANAL_NMC(I_GRID_PTR)) CYCLE
    endif

!*          1.2.1 NUMBER OF UPDATED POINTS, SUM OF CHANGES AND
!                 STANDARD DEVIATION

    ISUM     =  ISUM + 1
    ZTMP     =  PINCR(I_GRID_PTR)
    if (abs(ZTMP) > ZTOL) i_gtol = i_gtol + 1
    ZSUM     =  ZSUM  + ZTMP
    ZSD      =  ZSD   + ZTMP * ZTMP

!*          1.2.2 MAX. POSITIVE CHANGE AND LAT/LON INDEX

    IF(ZTMP > ZMAXVL) THEN
      ZMAXVL   =  ZTMP
      IROWMX   =  JLAT
      IPOIMX   =  JLON
    ENDIF

!*          1.2.3 MAX. NEGATIVE CHANGE AND LAT/LON INDEX

    IF(ZTMP < ZMINVL) THEN
      ZMINVL   =  ZTMP
      IROWMN   =  JLAT
      IPOIMN   =  JLON
    ENDIF

!*          1.2.4 CLOSE LON LOOP

  ENDDO
!*          1.3   CLOSE THE LAT. LOOP

ENDDO
!*
!-----------------------------------------------------------------------

!        2.       STATISTICS
!                 ----------


!*          2.1   AVERAGE CHANGE, STANDARD DEVIATION AND MAX. CHANGE

if (ISUM > 0) then
  ZAVERG   =  ZSUM / ISUM
  ZSD      =  SQRT((ZSD-2*ZSUM*ZAVERG+ISUM*ZAVERG*ZAVERG)/ISUM)
else
  ZAVERG   = 0
  ZSD      = 0
endif
ZMAXCH   =  MAX(ABS(ZMAXVL),ABS(ZMINVL))

!*          2.2   PRINT OUT STATISTICS

ZRES       = ARESOL(IROWMX)
DO   JLON     =   1     ,     NLOEN(IROWMX)
  ZLONV(JLON) = (JLON-1)*ZRES
ENDDO
ZLONMX     = ZLONV (IPOIMX)
if (ZLONMX > 180) ZLONMX = ZLONMX - 360
ZLATMX     = ALAT  (IROWMX)

ZRES       = ARESOL(IROWMN)
DO   JLON     =   1     ,     NLOEN(IROWMN)
  ZLONV(JLON) = (JLON-1)*ZRES

ENDDO
ZLONMN     = ZLONV (IPOIMN)
if (ZLONMN > 180) ZLONMN = ZLONMN - 360
ZLATMN     = ALAT  (IROWMN)

WRITE(NOUT,'('' *** STATISTICS OF "'',A,''"'')')  CD_NAME
WRITE(NOUT,'(''     NO. OF ANAL. POINTS  = '',I11  )') ISUM
WRITE(NOUT,'(''     SUM OF CHANGES       = '',F23.4)') ZSUM
if (present(PTOL)) then
  WRITE(NOUT,'(''            ABOVE TOLER.  = '',I11,&
   &'', TOL='',F10.4)') i_gtol, ZTOL
endif
WRITE(NOUT,'(''     AVERAGE  CHANGE      = '',F11.4)',advance='no') ZAVERG
WRITE(NOUT,'('',  STANDARD DEVIATION   = '',F11.4)') ZSD
WRITE(NOUT,'(''     MAX. CHANGE          = '',F11.4)') ZMAXCH
WRITE(NOUT,'(''     MAX. POSITIVE CHANGE = '',F11.4)',advance='no') ZMAXVL
WRITE(NOUT,'('' AT MODEL LAT./LON.   ='',2(1X,F11.4))')ZLATMX,ZLONMX
WRITE(NOUT,'(''     MAX. NEGATIVE CHANGE = '',F11.4)',advance='no') ZMINVL
WRITE(NOUT,'('' AT MODEL LAT./LON.   ='',2(1X,F11.4))')ZLATMN,ZLONMN
WRITE(NOUT,'('' *** END OF STATISTICS ***'')')
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------


RETURN
END SUBROUTINE STATSR
