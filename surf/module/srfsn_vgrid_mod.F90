MODULE SRFSN_VGRID_MOD
CONTAINS
SUBROUTINE SRFSN_VGRID(KIDIA, KFDIA, KLON, KLEVSN,LLNOSNOW,&
                       PSSN,PRSN,&
                       RLEVSNMIN,RLEVSNMAX, &
                       PDSNOUT)

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE ABORT_SURF_MOD

!**** *SRFSN_VGRID* - Define snow verical grid 
!     PURPOSE.
!     --------
!          THIS ROUTINE DEFINES THE SNOW VERTICAL GRID

!**   INTERFACE.
!     ----------
!          *SRFSN_VGRID* IS CALLED FROM *SRFSN_DRIVER*.

!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):
!    *KIDIA*      START POINT


!     INPUT PARAMETERS (REAL):
!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):
!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):
!    *PWLM1M*     SKIN RESERVOIR WATER CONTENT                   kg/m**2


!     OUTPUT PARAMETERS AT T+1 (UNFILTERED,REAL):
!    *PWL*        SKIN RESERVOIR WATER CONTENT                   kg/m**2


!     OUTPUT PARAMETERS (DIAGNOSTIC):
!    *PDHIIS*     Diagnostic array for interception layer (see module yomcdh)

!     METHOD.
!     -------
!          

!     EXTERNALS.
!     ----------
!          NONE.

!     REFERENCE.
!     ----------
!          

!     Modifications:
!     Original   E. Dutra      ECMWF     04/12/2015

!     ------------------------------------------------------------------

IMPLICIT NONE

! Declaration of arguments 
INTEGER(KIND=JPIM), INTENT(IN)   :: KIDIA
INTEGER(KIND=JPIM), INTENT(IN)   :: KFDIA
INTEGER(KIND=JPIM), INTENT(IN)   :: KLON
INTEGER(KIND=JPIM), INTENT(IN)   :: KLEVSN
LOGICAL           , INTENT(IN)   :: LLNOSNOW(:) 

REAL(KIND=JPRB), INTENT(IN) :: PSSN(:,:)
REAL(KIND=JPRB), INTENT(IN) :: PRSN(:,:) 

REAL(KIND=JPRB), INTENT(IN) :: RLEVSNMIN(:) 
REAL(KIND=JPRB), INTENT(IN) :: RLEVSNMAX(:) 

REAL(KIND=JPRB),    INTENT(OUT) :: PDSNOUT(:,:)

! Local variables 
INTEGER(KIND=JPRB) :: JL,JK
INTEGER(KIND=JPRB) :: KLMAX

REAL(KIND=JPRB)  :: ZLEVMAX(KLEVSN),ZLEVMINA(KLEVSN)
REAL(KIND=JPRB)  :: ZDSNTOT(KLON) , ZDSN(KLON,KLEVSN)
REAL(KIND=JPRB)  :: ZTMP0,ZTMP1,ZLEVSNA(KLON),ZEPSILON

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SRFSN_VGRID_MOD:SRFSN_VGRID',0,ZHOOK_HANDLE)

!    -----------------------------------------------------------------

! 0. Define constants from grid definition
ZEPSILON=10._JPRB*EPSILON(ZEPSILON)

  ! snow layer to absorbe residuals 
KLMAX=MINLOC(RLEVSNMAX,1)  
ZLEVMAX(:) = RLEVSNMAX(:)     
IF ( RLEVSNMAX(KLMAX) > 0._JPRB ) THEN
  CALL ABORT_SURF("SRFSN_VGRID: RLEVSNMAX(KLMAX) should be < 0")
ENDIF
ZLEVMAX(KLMAX) = 1.E10_JPRB 

  ! accumulated min snow depth 
ZLEVMINA(1) = RLEVSNMIN(1)
DO JK=2,KLEVSN
  ZLEVMINA(JK) = ZLEVMINA(JK-1) +  RLEVSNMIN(JK)
ENDDO

 ! layers snow depth 
ZDSN(KIDIA:KFDIA,:) = PSSN(KIDIA:KFDIA,:) / PRSN(KIDIA:KFDIA,:) 
 ! total snow depth 
ZDSNTOT(KIDIA:KFDIA) = SUM(ZDSN(KIDIA:KFDIA,:),DIM=2)


! 1. Find # of active snow layer
DO JL=KIDIA,KFDIA
  IF (LLNOSNOW(JL)) THEN
    ZLEVSNA(JL) = 1
  ELSE
    ZLEVSNA(JL) = 1
    DO JK=2,KLEVSN
      IF ( ZDSNTOT(JL) < ZLEVMINA(JK) ) THEN
        ZLEVSNA(JL) = JK-1
        EXIT
        ELSE
      ZLEVSNA(JL) = JK 
      ENDIF
    ENDDO
  ENDIF
ENDDO 

! 2. Apply the layering
PDSNOUT(KIDIA:KFDIA,:) = 0._JPRB
DO JL=KIDIA,KFDIA
  IF (LLNOSNOW(JL)) THEN
    PDSNOUT(JL,1) = ZDSNTOT(JL)
  ELSE
    IF (ZLEVSNA(JL) > 1 ) THEN
      PDSNOUT(JL,1) = MIN(ZDSNTOT(JL),ZLEVMAX(1))
      ZTMP0= (ZDSNTOT(JL)-PDSNOUT(JL,1)) / (ZLEVSNA(JL) - 1)
      ! 1st screen
      ZTMP1=PDSNOUT(JL,1)
      DO JK=2,ZLEVSNA(JL)
        PDSNOUT(JL,JK) = MIN(ZTMP0,ZLEVMAX(JK))
        ZTMP1=ZTMP1+ PDSNOUT(JL,JK)
      ENDDO
      ! Fix total
      IF (ZDSNTOT(JL)-ZTMP1 > ZEPSILON ) THEN
        PDSNOUT(JL,KLMAX) = PDSNOUT(JL,KLMAX) + ZDSNTOT(JL)-ZTMP1
      ENDIF
    ELSE
      PDSNOUT(JL,1) = ZDSNTOT(JL)
    ENDIF 
  ENDIF
ENDDO
                            
!    -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SRFSN_VGRID_MOD:SRFSN_VGRID',1,ZHOOK_HANDLE)

END SUBROUTINE SRFSN_VGRID
END MODULE SRFSN_VGRID_MOD