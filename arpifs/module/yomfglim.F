      MODULE YOMFGLIM

      IMPLICIT NONE
      SAVE


!*     YOMFGLIM - FIRST GUESS ERROR FLAG LIMITS
!                       DEFINED IN ROUTINE SUFGLIM

!        HEIKKI JARVINEN   ECMWF     10/6/95


!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     RAVRWS      R    WIND SPEED ABOVE WHICH WIND DIR. CHECK IS DONE
!     RDF060      R    WIND DIFF. OF 060 DEGREE (F.G. FLAG=1)
!     RDF090      R    WIND DIFF. OF 090 DEGREE (F.G. FLAG=2)
!     RDF120      R    WIND DIFF. OF 120 DEGREE (F.G. FLAG=3)

      REAL RAVRWS 
      REAL RDF060 
      REAL RDF090 
      REAL RDF120 

!-----------------------------------------------------------------------

      END MODULE YOMFGLIM
