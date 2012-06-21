      SUBROUTINE APLM1G(PF,PRXMIN,PDF1,KMODE,KNITER,KRZ)

!**** *APLM1G*

!     PURPOSE.
!     --------

!       Interface to the minimisation routine *M1QN3*.

!**   INTERFACE.
!     ----------

!     *CALL* *APLM1G(PF,PRXMIN,PDF1,KMODE,KNITER,KRZ)*

!         *PF*     - Value of the function at the minimum
!         *PRXMIN* - Minimum step (input)
!         *PDF1*   - Magnitude of the first step (input)
!         *KMODE*  - Diagnostic of the minimisation
!         *KNITER* - Maximum number of iterations (input)
!         *KRZ*    - Size of the working array

!     METHOD.
!     -------

!       Initializes additional parameters and calls *M1QN3*.

!     EXTERNALS.
!     ----------

!           M1QN3

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!     Modifications.
!     --------------
!        MODIFIED BY J.N THEPAUT : 93-04-07 (change of algorithm : M1QN3)
!        Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR


      USE YOMDIM   , ONLY : NSEFRE
      USE PTRSPOR  , ONLY : XRNM     ,XSNM
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

      REAL ZRZ(KRZ)
      INTEGER IZ(5)
      EXTERNAL SIMREL,PRSPL2
      EXTERNAL CTONB,CTCAB

!     ------------------------------------------------------------------

!*    1. PROCESSING.
!        -----------

      IMP = 4
      ZEPSR = 1.E-6
      ZEPSS = 1.E-12
      ISIM=2*KNITER
      KMODE=1
      IO = 6
      CALL GRTEST(SIMREL,PRSPL2,NSEFRE,XRNM,PF,XSNM,ZEPSS,10,NULOUT)
      CALL M1QN3(SIMREL,PRSPL2,CTONB,CTCAB,NSEFRE,XRNM,PF,XSNM,PRXMIN
     &          ,PDF1,ZEPSR,IMP,IO,KMODE
     &          ,KNITER,ISIM,IZ,ZRZ,KRZ)

      RETURN
      END SUBROUTINE APLM1G
