!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/put_bufx0.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:55:40 $
!-----------------------------------------------------------------
      SUBROUTINE PUT_BUFX0(HNAME,PFIELD,KRET)
!     #######################################################
!
!!****  *PUT_BUFX0* - put the real HNAME in a buffer contained in MODD_BUFX0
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
USE MODD_BUFX0,   ONLY :  JPDIMBUFX0,XBUFX0, CX0NAME, NWX0
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),             INTENT(IN)   :: HNAME        ! name of field
REAL,                         INTENT(IN)   :: PFIELD       ! data 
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
IF (.NOT. ALLOCATED(XBUFX0)) THEN
   ALLOCATE(XBUFX0(JPDIMBUFX0))
   ALLOCATE(CX0NAME(JPDIMBUFX0))
   NWX0=1
ELSE
!
NWX0 = NWX0+1
!
! test dimension compatibility
!
   IF (NWX0 > SIZE(XBUFX0)) THEN
      KRET=-1
      RETURN
   END IF
!
ENDIF
!
! test if field already in buffer
!
DO JI=1,NWX0-1
   IF (HNAME == CX0NAME(JI)) RETURN
END DO
!
! if every thing OK, put the new field into buffer
!
CX0NAME(NWX0) = HNAME
XBUFX0(NWX0) = PFIELD

!
!
END SUBROUTINE PUT_BUFX0
