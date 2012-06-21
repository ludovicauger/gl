      MODULE YOMOBF

      IMPLICIT NONE
      SAVE

!*
!      YOMOBF - OBSERVATION FILE/ARRAY PARAMETERS/TABLES

!        D. VASILJEVIC     ECMWF    18/09/1984

!     VARIABLE    / TYPE /                  MEANING                    /
!     --------      ----                    -------
!     NLNARR          I    OBS (CMA) POINTER
! @   NINLEN          I    INITIAL LENGTH OF OBS. (CMA) ARRAY
!     NLNRET          I    LENGTH OF RETRIEVED ARRAY
!     NSLOT           I    NEXT FREE SLOT FOR DEPARTURE
!     NMXDRCL         I    MAX. DATA REC. LEN.
!     CONFUSE         C    PREVIOSLY USED CONFIGURATION
!     CSTEPUSE        C    PREVIOSLY USED NSTOP
!     CCPREOBVN       C    PREOB VERSION NO.

! @   removed, now in yomcma.h

      CHARACTER*8 CCPREOBVN 
      CHARACTER*8 CONFUSE 
      CHARACTER*8 CSTEPUSE 
      INTEGER NLNRET 
      INTEGER NLNARR 
      INTEGER NMXDRCL 

!     ------------------------------------------------------------------

      END MODULE YOMOBF
