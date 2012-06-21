      SUBROUTINE SUWCOU

!**** *SETWCOU* - PRESET CONSTANTS *COMWCOU*.

!     P. VITERBO      E.C.M.W.F.      07/10/88

!     PURPOSE.
!     --------

!           PRESET CONSTANTS IN *YOEWCOU*.

!     INTERFACE.
!     ----------

!           *SETWCOU* IS CALLED FROM *INICOM*.

!     EXTERNALS
!     ---------

!           NONE.

!     Modified 97/06/13 J. Bidlot removal of nxcodc, nxcodu, nxcodv     
!     Modified 98/08/11 J. Bidlot CBEGDAT is now 12 character long 


      USE YOEWCOU  , ONLY : NLONW    ,NLATW    ,NLON1W   ,NLAT1W   ,
     &            NNORXW   ,NDURAT   ,NRESUM   ,RSOUTW   ,RNORTW   ,
     &            RDEGREW  ,CBEGDAT
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT0   , ONLY : NSTOP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS


#include "fcttim.h"

      NRESUM=-999

      NLATW=(RNORTW-RSOUTW)/RDEGREW+1.0001
      NLONW=360./RDEGREW+.0001
      NLAT1W=180./RDEGREW+1.0001
      NLON1W=NLONW

      NNORXW=(90.-RNORTW)/RDEGREW+.01


!     DEFINE INITIAL DATE

      IHH=NCTH(NSSSSS)
      IMN=REAL((NSSSSS-IHH*3600))/60.
      WRITE(CBEGDAT(1:8),'(I8)') NINDAT
      WRITE(CBEGDAT(9:12),'(I4.4)') IHH*100+IMN

!     DURATION IN MINUTES 

      NDURAT=REAL(NSTOP)*TSTEP/60.+0.01

      RETURN
      END SUBROUTINE SUWCOU
