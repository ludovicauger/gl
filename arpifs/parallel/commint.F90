SUBROUTINE COMMINT(KINT,KDIM,KIOMASTER,KTAG)

!**** *COMMINT* Send KINT array from KIOMASTER to all other PE's

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *COMMINT(KINT,KDIM,KTAG)

!        Explicit arguments : KINT       - data
!        -------------------- KDIM       - dimension
!                             KIOMASTER  - the PE that sends the data
!                             KTAG       - communication tag

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  - Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 97-10-10 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM)               :: KINT(KDIM) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KIOMASTER 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTAG 
INTEGER(KIND=JPIM) ::  IMSGLEN, ISEND, ITAG, JROC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('COMMINT',0,ZHOOK_HANDLE)
ITAG=KTAG

IF (MYPROC == KIOMASTER) THEN

  DO JROC=1,NPROC-1
    ISEND=MYSENDG(JROC)
    CALL MPL_SEND(KINT(1:KDIM),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
     & CDSTRING='COMMINT:')  
  ENDDO
ELSE
  CALL MPL_RECV(KINT(1:KDIM),KSOURCE=NPRCIDS(KIOMASTER),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='COMMINT:')  
  IF (IMSGLEN /= KDIM) CALL ABOR1('COMMINT : '//&
   & ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')  
ENDIF

IF (LHOOK) CALL DR_HOOK('COMMINT',1,ZHOOK_HANDLE)
END SUBROUTINE COMMINT
