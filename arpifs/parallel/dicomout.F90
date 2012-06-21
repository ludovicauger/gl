SUBROUTINE DICOMOUT(CNOMA,KNOMA,PVALCO,KLONGD,KDIM,KTAG,KFIELD)


!**** *DICOMOUT*  Communicate arrays of compressed fields to the first processor

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *DICOMOUT(CNOMA,KNOMA,PVALCO,KLONGD,KDIM,KTAG)

!        Explicit arguments :
!        --------------------
!               CNOMA : character*16
!               KNOMA : effective length of CNOMA
!               PVALCO : compressed field
!               KLONGD : effective length (in REAL 64 bits) of PVALCO
!               KDIM : Declared dimension of PVALCO in calling routine
!               KTAG : loop index in calling routine
!               KFIELD : loop index in calling routine

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation
!       the dimension of local array MESS MUST be equal to local value of MAXMESS
!       (if declaration of CNOMA changes, then MAXMESS must be changed accordingly)

!     Externals.
!     ----------
!     SCATMSG, divide a received message into arrays of different types
!     GATHMSG, concatenate several arrays of different types in one message

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group Meteo-France

!     Modifications.
!     --------------
!        Original: 98-02-19
!        Optimized : 98-06  : Only one message sent or received,      
!                             Introduce PACKMSG and UNPKMSG
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDOM
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC   ,NPRCIDS
USE YOMTAG   , ONLY : MTAGPART
USE YOMMPI   , ONLY : MREALT   ,MINTET
USE YOMOP    , ONLY : MAXFIELD
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KFIELD
INTEGER_M :: KTAG



CHARACTER*(16) CNOMA
REAL_B :: PVALCO(KDIM)
INTEGER_M :: KNOMA,KLONGD
INTEGER_M :: MCHAR
INTEGER_M :: MESS(2*KDIM+16+3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ITAGR, JMSGLEN, JSENDR, MAXMESS, MSGLON

!     ------------------------------------------------------------------

MAXMESS = 2*KDIM+16+3
MESS=0

IF ( NPROC > 1 ) THEN

  ITAGR=MTAGPART+KFIELD*MAXFIELD*NPROC+KFIELD*JPOSDOM+KTAG

  IF (MYPROC == 1) THEN

    CALL MPL_RECV(MESS(1:MAXMESS),KTAG=ITAGR, &
     & KOUNT=JMSGLEN,CDSTRING='DICOMOUT:')
    IF (JMSGLEN /= MESS(3)) CALL ABOR1('DICOMOUT: RECEIVED'//&
     &' MESSAGE LENGTH OF WRONG SIZE')

!         write(NULOUT,*) 'Dicomout-recv ',JSENDR,ITAGR,JTAGR,
!    &                    JMSGLEN,KTAG,KFIELD
!         call flush(NULOUT)

    PVALCO = 0.E0_JPRB
    KNOMA=0
    CNOMA = ' '
    CALL UNPKMSG(CNOMA,KNOMA,PVALCO,KLONGD,MESS,MAXMESS)

  ELSE

    MSGLON = 2*KLONGD + KNOMA + 3
    CALL PACKMSG(CNOMA,KNOMA,PVALCO,KLONGD,MESS,MSGLON)

!         write(NULOUT,*) 'Dicomout-send ',ITAGR,MSGLON,KTAG,KFIELD
!         call flush(NULOUT)

    CALL MPL_SEND(MESS(1:MSGLON),KDEST=NPRCIDS(1),KTAG=ITAGR, &
             &   CDSTRING='DICOMOUT:')
  ENDIF
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE DICOMOUT
