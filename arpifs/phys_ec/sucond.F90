!OPTIONS XOPT(HSFUN)
SUBROUTINE SUCOND ( KULOUT , KLEV , PETA )

!**** *SUCOND* - INITIALIZE COMMON YOECND CONTROLLING LARGE-SCALE COND.

!     PURPOSE.
!     --------
!           INITIALIZE YOECND, THE COMMON THAT CONTROLS THE
!           LARGE-SCALE CONDENSATION ROUTINE OF THE MODEL.

!**   INTERFACE.
!     ----------
!        CALL *SUCOND* FROM *SUPHEC*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECND

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Bechtold    11-Dec-2005 Change value of REPQMI
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG
USE YOEPHY   , ONLY : LEEVAP
USE YOECND   , ONLY : CEVAPCU  ,REPFLM   ,REPFLS   ,REPQMI

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PETA(KLEV) 
!      ----------------------------------------------------------------

!*       0.    ARRAY DIMENSIONS
!              ----------------

INTEGER(KIND=JPIM) :: JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUCOND',0,ZHOOK_HANDLE)
DO JK=1,KLEV
  IF(LEEVAP) THEN
    CEVAPCU(JK)=1.93E-6_JPRB*261._JPRB*SQRT(1.E3_JPRB/(38.3_JPRB*0.293_JPRB)&
     & *SQRT(PETA(JK))) * 0.5_JPRB/RG  
  ELSE
    CEVAPCU(JK)=0.0_JPRB
  ENDIF
ENDDO

REPFLM=1.E-24_JPRB
REPFLS=SQRT(REPFLM)

!REPQMI=1.E-12_JPRB
REPQMI=1.E-8_JPRB

!     -----------------------------------------------------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOECND '')')

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCOND',1,ZHOOK_HANDLE)
END SUBROUTINE SUCOND
