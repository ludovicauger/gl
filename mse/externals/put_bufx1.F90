!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/put_bufx1.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:56:46 $
!-----------------------------------------------------------------
      SUBROUTINE PUT_BUFX1(HNAME,KDIM,PFIELD,KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *PUT_BUFX1* - put the real field HNAME in a buffer contained in MODD_BUFX1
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
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005
!!      P.Marguinaud : 11-09-2012 : Fix uninitialized variable
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_BUFX1,   ONLY :  JPDIMBUFX1,XBUFX1, CX1NAME, NWX1
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=*),             INTENT(IN)   :: HNAME        ! name of field
INTEGER(KIND=JPIM),                      INTENT(IN)   :: KDIM      !  number of points
REAL(KIND=JPRB), DIMENSION(KDIM),        INTENT(IN)   :: PFIELD ! array containing the data field
INTEGER(KIND=JPIM),                      INTENT(OUT)  :: KRET      !  error code
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER ::                                    JI    !loop index
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PUT_BUFX1',0,ZHOOK_HANDLE)
KRET=0
!
!
! test if buffer exist (if not, allocate buffer)
!
IF (.NOT. ALLOCATED(XBUFX1)) THEN
   ALLOCATE(XBUFX1(KDIM,JPDIMBUFX1))
   ALLOCATE(CX1NAME(JPDIMBUFX1))
   CX1NAME=''
   NWX1=1
ELSE
NWX1 = NWX1+1
!
! test dimension compatibility
!
   IF (NWX1 > SIZE(XBUFX1,2)) THEN
      KRET=-1
      IF (LHOOK) CALL DR_HOOK('PUT_BUFX1',1,ZHOOK_HANDLE)
      RETURN
   END IF
!
   IF (KDIM /= SIZE(XBUFX1,1)) THEN
      KRET=-2
      IF (LHOOK) CALL DR_HOOK('PUT_BUFX1',1,ZHOOK_HANDLE)
      RETURN
   END IF
ENDIF
!
! test if field already in buffer
!
DO JI=1,NWX1-1
   IF (HNAME == CX1NAME(JI))  THEN
     IF (LHOOK) CALL DR_HOOK('PUT_BUFX1',1,ZHOOK_HANDLE)
     RETURN
   ENDIF
END DO
!
! if every thing OK, put the new field into buffer
!
CX1NAME(NWX1) = HNAME
XBUFX1(:,NWX1) = PFIELD(:)
!
!
IF (LHOOK) CALL DR_HOOK('PUT_BUFX1',1,ZHOOK_HANDLE)
END SUBROUTINE PUT_BUFX1
