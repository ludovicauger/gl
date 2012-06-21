      MODULE YOEOZOC

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*     *YOEOZOC* SPECTRAL DISTRIBUTION OF OZONE
!     ------------------------------------------------------------------


      REAL COZQC(21) 
      REAL COZQS(15) 
      REAL COZHC(21) 
      REAL COZHS(15) 

      REAL RSINC(19) 
      REAL ROZT(19,0:35) 
      REAL RPROC(0:35) 

!*     *YOEOZOC* SPECTRAL DISTRIBUTION OF OZONE
!                     (TRIANGULAR *T5* TRUNCATION FOR OZONE).

!     R.G AND M.J        E.C.M.W.F.     29/11/82.

!      NAME     TYPE      PURPOSE
!      ----     ----      -------

!     *COZ__*   REAL      *REFERS TO *OZONE.
!     *C___C*   REAL      *REFERS TO *COS COMPONENT.
!     *C___S*   REAL      *REFERS TO *SIN COMPONENT.
!       ----------------------------------------------------------------
      END MODULE YOEOZOC
