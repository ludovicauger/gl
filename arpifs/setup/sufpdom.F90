SUBROUTINE SUFPDOM(CDOM,KXDOM,KFPDOM,CDSTRIN,KDIM,KSTRIN,KNDOM,KDOM)

#ifdef DOC

!**** *SUFPDOM*  - INITIALIZE LIST OF POST-PROCESSING SUBDOMAINS

!     PURPOSE.
!     --------
!        To read the list of subdomains as a character string and convert it
!        into an integer array. In the string, the subdomain names are
!        separated with a ":"
!        In the string is blank, all the subdomains are required

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPDOM*

!        EXPLICIT ARGUMENTS
!        --------------------
!                INPUT :
!           CDOM    : possible names of the subdomains
!           KXDOM   : dimension of CDOM
!           KFPDOM  : maximum number of subdomains
!           CDSTRIN : character array containing the list of subdomains
!           KDIM    : maximum number of character strings
!           KSTRIN  : number of character strings
!                 OUTPUT :
!           KNDOM   : number of subdomains
!           KDOM    : subdomains indexes for each string

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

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
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KFPDOM
INTEGER_M :: KSTRIN
INTEGER_M :: KXDOM



CHARACTER*(*) CDOM(KXDOM)
CHARACTER*(*) CDSTRIN(KDIM)
CHARACTER*1 CLSEP
INTEGER_M :: KNDOM(KSTRIN), KDOM(KFPDOM,KSTRIN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ID, IEND, ILOC, IST, JD, JS


!     ILEND   : string length of CDOM
!     ILEN    : string length of CDSTRIN

!*       1. LOOP ON STRINGS
!           ---------------

DO JS=1,KSTRIN
  IF (CDSTRIN(JS) == ' ') THEN
    KNDOM(JS)=KFPDOM
    DO JD=1,KFPDOM
      KDOM(JD,JS)=JD
    ENDDO
  ELSE
    KNDOM(JS)=0
    CLSEP=':'
    IEND=-1
!        loop on substrings
    112 CONTINUE

    IST=IEND+2
    ILOC=INDEX(CDSTRIN(JS)(IST:),CLSEP)
    IF (ILOC == 0) THEN
      IEND=LEN(CDSTRIN(JS))
    ELSE
      IEND=(ILOC-1)+(IST-1)
    ENDIF
!        treatment
    ID=0
    DO JD=1,KFPDOM
      IF (CDSTRIN(JS)(IST:IEND) == CDOM(JD)) ID=JD
    ENDDO
    IF (ID == 0) THEN
      CALL ABOR1(' UNKNOWN SUBDOMAIN ')
    ELSE
      KNDOM(JS)=KNDOM(JS)+1
      KDOM(KNDOM(JS),JS)=ID
    ENDIF

    IF (IEND < LEN(CDSTRIN(JS))) GO TO 112
  ENDIF
ENDDO

RETURN
END SUBROUTINE SUFPDOM



