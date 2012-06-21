SUBROUTINE FLAGO2N( KO2N )

!-----------------------------------------------------------------------
!  FLAGO2N : Conversion des flags format MF vers le format CEPMMT et vice-versa
!  -------   Flags conversion, from MF format to ECMWF format and vice-versa
!  auteur                : Ph.Caille 09/98
!  modifications         :
!  Sous-programme amont  : SCREEN
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP
USE YOMDIMO  , ONLY : NOBTOT
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMREV1  ,NCMRBLE  ,NCMNLV
USE YOMCMBDY , ONLY : NCMDSTA  ,NCMFLG   ,NCMDEV1  ,NCMDBLE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KO2N

INTEGER_M ::   I84210(0:8)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADO, IADW, IBLN, ICLN, ICLNCO, ICQE, ICQECO,&
             &ICQF, ICQFCO, ICQK, ICQKCO, ICQV, ICQVCO, &
             &IDBLE, IDEV1, IDSTA, IDSTA1, IDSTA2, IDSTA3, &
             &IDSTA4, IFLG, IHLN, INCLN, INCQE, INCQF, &
             &INCQK, INCQV, INLV, IRBLE, IREV1, JO, JW


#include "fcobs.h"
#include "qabitu.h"

ICQFCO = 1
ICQECO = 5
ICQKCO = 9
ICQVCO = 13
ICLNCO = 17
I84210 = 0

IF ( KO2N == 1 ) THEN
  I84210(1) = 0
  I84210(2) = 1
  I84210(4) = 2
  I84210(8) = 3
ELSEIF ( KO2N == -1 ) THEN
  I84210(0) = 1
  I84210(1) = 2
  I84210(2) = 4
  I84210(3) = 8
ELSE
  CALL ABOR1('wrong value for FLAGO2N argument')
ENDIF

!-----------------------------------------------------------------------

!  - 1 -  For each observation
!         --------------------

DO JO=1,NOBTOT
  IADO  = MOBPNT(JO)
  IHLN  = INT(ROBSAR(IADO+NCMHLN))
  IBLN  = INT(ROBSAR(IADO+NCMBLN))
  IREV1 = INT(ROBSAR(IADO+NCMREV1))
  IRBLE = INT(ROBSAR(IADO+NCMRBLE))
  INLV  = INT(ROBSAR(IADO+NCMNLV))

!-----------------------------------------------------------------------

!  - 2 -  For each variable
!         -----------------

  DO JW=1,INLV
    IADW  = IADO + IHLN + (JW-1)*IBLN

!  - 2.1 -  analysis flag (NCMFLG)
!           ----------------------

    IF ( KO2N == 1 ) THEN
      IFLG  = INT(ROBSAR(IADW+NCMFLG))
      ICQF  = KBITLU(IFLG,ICQFCO,4)
      ICQE  = KBITLU(IFLG,ICQECO,4)
      ICQK  = KBITLU(IFLG,ICQKCO,4)
      ICQV  = KBITLU(IFLG,ICQVCO,4)
      ICLN  = KBITLU(IFLG,ICLNCO,4)
      INCQF = I84210( ICQF )
      INCQE = I84210( ICQE )
      INCQK = I84210( ICQK )
      INCQV = I84210( ICQV )
      INCLN = I84210( ICLN )
      IFLG  = 0
      IFLG  = KBITEC(IFLG,INCQF,ICQFCO)
      IFLG  = KBITEC(IFLG,INCQE,ICQECO)
      IFLG  = KBITEC(IFLG,INCQK,ICQKCO)
      IFLG  = KBITEC(IFLG,INCQV,ICQVCO)
      IFLG  = KBITEC(IFLG,INCLN,ICLNCO)
      ROBSAR(IADW+NCMFLG) = REAINT(IFLG)
    ELSE
      IDSTA  = INT(ROBSAR(IADW+NCMDSTA))
      IDSTA1 = KBITLU(IDSTA,1,1)
      IDSTA2 = KBITLU(IDSTA,2,1)
      IDSTA3 = KBITLU(IDSTA,3,1)
      IDSTA4 = KBITLU(IDSTA,4,1)
      IFLG   = 0
      IF ( IDSTA1 == 1 ) THEN
        IFLG = KBIT1OU0(IFLG,1,1)
      ELSE
        IF ( IDSTA2 == 1 ) IFLG = KBIT1OU0(IFLG,1,2)
        IF ( IDSTA4 == 1 ) IFLG = KBIT1OU0(IFLG,1,4)
        IF ( IDSTA3 == 1 ) THEN
          IFLG = KBIT1OU0(IFLG,1,3)
        ELSE
          IFLG = KBIT1OU0(IFLG,1,1)
        ENDIF
      ENDIF
      ROBSAR(IADW+NCMFLG) = REAINT(IFLG)
    ENDIF

!  - 2.2 -  data event first part flag (NCMDEV1)
!           ------------------------------------

    IDEV1 = INT(ROBSAR(IADW+NCMDEV1))

!  - 2.3 -  data black-list event (NCMDBLE)
!           -------------------------------

    IDBLE = INT(ROBSAR(IADW+NCMDBLE))
  ENDDO
ENDDO

!-----------------------------------------------------------------------

RETURN
END SUBROUTINE FLAGO2N
