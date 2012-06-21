      MODULE YOMFGLIM

      IMPLICIT NONE
      SAVE


!*     YOMFGLIM - FIRST GUESS ERROR FLAG LIMITS
!                       DEFINED IN ROUTINE SUFGLIM

!        HEIKKI JARVINEN   ECMWF     10/6/95


!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     RMULWF      R    ERROR LIMIT FOR WIND              F.G. FLAG
!     RMULZF      R    ERROR LIMIT FOR GEOPOTENTIAL      F.G. FLAG
!     RMULPS      R    ERROR LIMIT FOR SURFACE PRESSURE  F.G. FLAG
!     RMULDZ      R    ERROR LIMIT FOR THICKNESS         F.G. FLAG
!     RMULTF      R    ERROR LIMIT FOR TEMPERATURE       F.G. FLAG
!     RMULRH      R    ERROR LIMIT FOR RELATIVE HUMIDITY F.G. FLAG
!     RMULQF      R    ERROR LIMIT FOR SPECIFIC HUMIDITY F.G. FLAG
!     RAVRWS      R    WIND SPEED ABOVE WHICH WIND DIR. CHECK IS DONE
!     RDF060      R    WIND DIFF. OF 060 DEGREE (F.G. FLAG=1)
!     RDF090      R    WIND DIFF. OF 090 DEGREE (F.G. FLAG=2)
!     RDF120      R    WIND DIFF. OF 120 DEGREE (F.G. FLAG=3)


      REAL RMULWF(3) 
      REAL RMULZF(3) 
      REAL RMULPS(3) 
      REAL RMULDZ(3) 
      REAL RMULTF(3) 
      REAL RMULRH(3) 
      REAL RMULQF(3) 
      REAL RAVRWS 
      REAL RDF060 
      REAL RDF090 
      REAL RDF120 

!-----------------------------------------------------------------------

      END MODULE YOMFGLIM
