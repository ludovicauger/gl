!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/put_bufx1.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:56:46 $
!-----------------------------------------------------------------
      SUBROUTINE PUT_BUFN1(HNAME,KDIM,KFIELD,KRET)
!     #######################################################
!
!!****  *PUT_BUFN1* - put the integer array HNAME in a buffer contained in MODD_BUFN1
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_BUFN1,   ONLY :  JPDIMBUFN1, NBUFN1, CN1NAME, NWN1
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),             INTENT(IN)   :: HNAME        ! name of field
INTEGER,                      INTENT(IN)   :: KDIM      !  number of points
REAL, DIMENSION(KDIM),        INTENT(IN)   :: KFIELD ! array containing the data field
INTEGER,                      INTENT(OUT)  :: KRET      !  error code
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER ::                                    JI    !loop index
!-------------------------------------------------------------------------------
!
KRET=0
!
!
! test if buffer exist (if not, allocate buffer)
!
IF (.NOT. ALLOCATED(NBUFN1)) THEN
   ALLOCATE(NBUFN1(KDIM,JPDIMBUFN1))
   ALLOCATE(CN1NAME(JPDIMBUFN1))
   NWN1=1
ELSE
NWN1 = NWN1+1
!
! test dimension compatibility
!
   IF (NWN1 > SIZE(NBUFN1,2)) THEN
      KRET=-1
      RETURN
   END IF
!
   IF (KDIM /= SIZE(NBUFN1,1)) THEN
      KRET=-2
      RETURN
   END IF
ENDIF
!
! test if field already in buffer
!
DO JI=1,NWN1-1
   IF (HNAME == CN1NAME(JI)) RETURN
END DO
!
! if every thing OK, put the new field into buffer
!
CN1NAME(NWN1) = HNAME
NBUFN1(:,NWN1) = KFIELD(:)
!
!
END SUBROUTINE PUT_BUFN1
