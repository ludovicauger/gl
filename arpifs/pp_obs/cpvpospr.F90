SUBROUTINE CPVPOSPR(CDCONF)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMVPOS  , ONLY : QFPTYPE

#ifdef DOC

!**** *CPVPOSPR*  - COMPUTE FIELD POINTERS FOR VERTICAL POST-PROCESSING

!     PURPOSE.
!     --------
!        Compute the pointers of the post-processing fields so that
!        the fields are stored one after the others in the arrays
!        - GT1 (fitted fields) 
!        - GAUX (not fitted fields).
!        - DYNFP (horizontally post-processed fields).
!        Fields not requested are pointing at adress 0

!**   INTERFACE.
!     ----------
!       *CALL* *CPVPOSPR*

!        EXPLICIT ARGUMENTS
!        --------------------
!           INPUT  :
!        CDCONF   : Configuration of work for vertical post-processing

!        IMPLICIT ARGUMENTS
!        -----------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-01-20 Thierry Bergot (spectral filtering for all
!                   3D fields if LDDER=.TRUE., except wind component and Psi/Khi)
!    R. El Khatib : 97-06-02  3 NH fields
!    R. El Khatib : 98-12-11 Cleanup pp of liquid water
!    D.Dent       : 99-05-06 Support for log surface pressure
!    A.Beljaars   : 00-03-06 Extra field 2 and 3 moved from spectral to gp
!    D. Dent      : 00-04-12 Support for computation of Montgomery geopotential
!    R. El Khatib : 99-12-01 Enable processing of spectral ozone
!    R. El Khatib : 00-09-26 substantial rewrite
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

CHARACTER(LEN=1), INTENT(IN) :: CDCONF

INTEGER_M :: IPTRGT1  ! last pointer for GT1
INTEGER_M :: IPTRGPX  ! last pointer for GAUX
INTEGER_M :: IPTRGFP  ! last pointer for DYNFP
INTEGER_M :: J

!     ------------------------------------------------------------------

!*       1.    COMPUTE POINTERS
!              ----------------

IPTRGT1=1
IPTRGPX=1
IPTRGFP=1

IF (CDCONF == 'B' .OR. CDCONF == 'V' .OR. CDCONF == 'T' .OR.&
 & CDCONF == 'H' .OR. CDCONF == 'S') THEN

! Compute pointers for GT1 & GAUX ; reset pointers for DYNFP
  QFPTYPE%IGT1(:)=0
  QFPTYPE%IGPX(:)=0
  QFPTYPE%IGFP(:)=0
  DO J=1,JPOSDYN
    IF (QFPTYPE%LL(J)) THEN
      IF (QFPTYPE%IFIT(J) == 1) THEN
        QFPTYPE%IGT1(J)=IPTRGT1
        IPTRGT1=IPTRGT1+QFPTYPE%ISKP(J)*QFPTYPE%ILEV(J)
      ELSEIF(QFPTYPE%IFIT(J) == 0) THEN 
        QFPTYPE%IGPX(J)=IPTRGPX
        IPTRGPX=IPTRGPX+QFPTYPE%ILEV(J)
      ELSE
        CALL ABOR1('CPVPOSPR : INTERNAL ERROR QFPTYPE%IFIT')
      ENDIF
    ENDIF
  ENDDO

ELSEIF (CDCONF == 'M') THEN

! Compute pointers for GAUX only ; reset pointers for GT1 & DYNFP
  QFPTYPE%IGT1(:)=0
  QFPTYPE%IGPX(:)=0
  QFPTYPE%IGFP(:)=0
  DO J=1,JPOSDYN  
    IF (QFPTYPE%LL(J)) THEN
      IF(QFPTYPE%IFIT(J) == 0) THEN 
        QFPTYPE%IGPX(J)=IPTRGPX
        IPTRGPX=IPTRGPX+QFPTYPE%ILEV(J)
      ELSE
        CALL ABOR1('CPVPOSPR : INTERNAL ERROR QFPTYPE%IFIT')
      ENDIF
    ENDIF
  ENDDO

ELSEIF (CDCONF == 'Z' .OR. CDCONF == 'E') THEN

! Compute pointers for DYNFP ; keep pointers for GAUX ; reset pointers for GT1
! => needs consistancy witth cpfpds for the time being
  QFPTYPE%IGT1(:)=0
  QFPTYPE%IGFP(:)=0
  DO J=1,JPOSDYN  
    IF (QFPTYPE%LL(J)) THEN
      QFPTYPE%IGFP(J)=IPTRGFP
      IPTRGFP=IPTRGFP+QFPTYPE%ILEV(J)
    ENDIF
  ENDDO

ENDIF


!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CPVPOSPR
