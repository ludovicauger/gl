!     #########
      SUBROUTINE PT_BY_PT_TREATMENT(KLUOUT,PLAT,PLON,PVALUE,HSUBROUTINE,KNBLINES,PNODATA)
!     ###################################################################
!
!!**** *PT_BY_PT_TREATMENT* 
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson          Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    12/09/95
!!                27/03/96 (V. Masson) modify the arguments for the call of 
!!                         interpolation subroutine
!!                06/2009 (B. Decharme) call Topographic index statistics calculation
!!                09/2014 (C. Wastl) modifications for orographic shadowing
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODI_AVERAGE1_COVER
USE MODI_AVERAGE1_OROGRAPHY
USE MODI_AVERAGE1_CTI
USE MODI_AVERAGE1_LDB
USE MODI_AVERAGE1_MESH
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,           INTENT(IN) :: KLUOUT
REAL,DIMENSION(:), INTENT(IN) :: PLAT
REAL,DIMENSION(:), INTENT(IN) :: PLON
REAL,DIMENSION(:), INTENT(IN) :: PVALUE
 CHARACTER(LEN=6), INTENT(IN)  :: HSUBROUTINE   ! Name of the subroutine to call
INTEGER, OPTIONAL, INTENT(IN) :: KNBLINES
REAL, OPTIONAL,    INTENT(IN) :: PNODATA
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!orographic shadowing
LOGICAL :: L_SHA
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER :: INBLINES
!----------------------------------------------------------------------------
!
      L_SHA=.FALSE.

      IF (LHOOK) CALL DR_HOOK('PT_BY_PT_TREATMENT',0,ZHOOK_HANDLE)
      INBLINES = 1
      IF (PRESENT(KNBLINES)) INBLINES = KNBLINES

      SELECT CASE (HSUBROUTINE)

      CASE ('A_COVR')
      IF (PRESENT(PNODATA)) THEN
        CALL AVERAGE1_COVER(KLUOUT,INBLINES,PLAT,PLON,PVALUE,PNODATA)
      ELSE
        CALL AVERAGE1_COVER(KLUOUT,INBLINES,PLAT,PLON,PVALUE)
      ENDIF

      CASE ('A_OROG')
      IF (PRESENT(PNODATA)) THEN
        CALL AVERAGE1_OROGRAPHY(KLUOUT,INBLINES,PLAT,PLON,PVALUE,L_SHA,PNODATA)
      ELSE
        CALL AVERAGE1_OROGRAPHY(KLUOUT,INBLINES,PLAT,PLON,PVALUE,L_SHA)
      ENDIF

      CASE ('A_CTI ')
      IF (PRESENT(PNODATA)) THEN
        CALL AVERAGE1_CTI(KLUOUT,INBLINES,PLAT,PLON,PVALUE,PNODATA)
      ELSE
        CALL AVERAGE1_CTI(KLUOUT,INBLINES,PLAT,PLON,PVALUE)
      ENDIF

      CASE ('A_LDBD')
      IF (PRESENT(PNODATA)) THEN
        CALL AVERAGE1_LDB(KLUOUT,INBLINES,PLAT,PLON,PVALUE,'D',PNODATA)
      ELSE
        CALL AVERAGE1_LDB(KLUOUT,INBLINES,PLAT,PLON,PVALUE,'D')
      ENDIF
              
      CASE ('A_LDBS')
      IF (PRESENT(PNODATA)) THEN
        CALL AVERAGE1_LDB(KLUOUT,INBLINES,PLAT,PLON,PVALUE,'S',PNODATA)
      ELSE
        CALL AVERAGE1_LDB(KLUOUT,INBLINES,PLAT,PLON,PVALUE,'S')
      ENDIF
                    
      CASE ('A_MESH')
      IF (PRESENT(PNODATA)) THEN
        CALL AVERAGE1_MESH(KLUOUT,INBLINES,PLAT,PLON,PVALUE,PNODATA)
      ELSE
        CALL AVERAGE1_MESH(KLUOUT,INBLINES,PLAT,PLON,PVALUE)
      ENDIF
 
      CASE ('A_SHAD')
      L_SHA=.TRUE.
      IF (PRESENT(PNODATA)) THEN
        CALL AVERAGE1_OROGRAPHY(KLUOUT,INBLINES,PLAT,PLON,PVALUE,L_SHA,PNODATA)    
      ELSE
        CALL AVERAGE1_OROGRAPHY(KLUOUT,INBLINES,PLAT,PLON,PVALUE,L_SHA)    
      ENDIF
              
      END SELECT
IF (LHOOK) CALL DR_HOOK('PT_BY_PT_TREATMENT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE PT_BY_PT_TREATMENT
