!OPTIONS XOPT(NOEVAL)
SUBROUTINE SWTT15 (KIDIA,KFDIA,KLON,KNU,KA,PU,PTR)

!**** *SWTT15* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!****            FROZEN VERSION (CYCLE 15) OF SWTT

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR ALL THE
!     ABSORBERS (H2O, UNIFORMLY MIXED GASES, AND O3) IN THE TWO SPECTRAL
!     INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWTT15* IS CALLED FROM *SW15*.

!        EXPLICIT ARGUMENTS :
!        --------------------
! KNU    :                     ; INDEX OF THE SPECTRAL INTERVAL
! KA     :                     ; INDEX OF THE ABSORBER
! PU     : (KLON)             ; ABSORBER AMOUNT
!     ==== OUTPUTS ===
! PTR    : (KLON)             ; TRANSMISSION FUNCTION

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          TRANSMISSION FUNCTION ARE COMPUTED USING PADE APPROXIMANTS
!     AND HORNER'S ALGORITHM.

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 88-12-15 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YOMSW15  , ONLY : APAD15   ,BPAD15   ,D15

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTR(KLON) 
!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

!-----------------------------------------------------------------------

!              ------------

REAL(KIND=JPRB) :: ZR1(KLON), ZR2(KLON)

INTEGER(KIND=JPIM) :: JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

!*         1.      HORNER'S ALGORITHM TO COMPUTE TRANSMISSION FUNCTION

IF (LHOOK) CALL DR_HOOK('SWTT15',0,ZHOOK_HANDLE)
DO JL = KIDIA,KFDIA
  ZR1(JL) = APAD15(KNU,KA,1) + PU(JL) * (APAD15(KNU,KA,2) + PU(JL)&
   & * ( APAD15(KNU,KA,3) + PU(JL) * (APAD15(KNU,KA,4) + PU(JL)&
   & * ( APAD15(KNU,KA,5) + PU(JL) * (APAD15(KNU,KA,6) + PU(JL)&
   & * ( APAD15(KNU,KA,7) ))))))  

  ZR2(JL) = BPAD15(KNU,KA,1) + PU(JL) * (BPAD15(KNU,KA,2) + PU(JL)&
   & * ( BPAD15(KNU,KA,3) + PU(JL) * (BPAD15(KNU,KA,4) + PU(JL)&
   & * ( BPAD15(KNU,KA,5) + PU(JL) * (BPAD15(KNU,KA,6) + PU(JL)&
   & * ( BPAD15(KNU,KA,7) ))))))  

!*         2.      ADD THE BACKGROUND TRANSMISSION

  PTR(JL) = (ZR1(JL) / ZR2(JL)) * (1.0_JPRB - D15(KNU,KA)) + D15(KNU,KA)
ENDDO

IF (LHOOK) CALL DR_HOOK('SWTT15',1,ZHOOK_HANDLE)
END SUBROUTINE SWTT15
