SUBROUTINE FPLAKE(KST,KEND,KFPROMA,KICLAC,PIVG,PCLI,PROW)


#include "tsmbkind.h"

USE YOMCLI   , ONLY : NTPLAC   ,NTPMER

#ifdef DOC

!**** *FPLAKE*  - FULL-POS corrector for lakes & islands : overwrite with
!                 climatology data

!     PURPOSE.
!     --------
!        To correct physical fields after the horizontal interpolations or
!        biperiodicisations so that lakes & islands points are overwritten
!        with climatology data

!**   INTERFACE.
!     ----------
!       *CALL* *FPLAKE*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KST    : first output point in row
!         KEND   : last output point in row
!         KFPROMA: length of the output row
!         KICLAC : Lake/Island indicator
!                  =1 : lake created
!                  =2 : island created
!         PIVG   : Index of vegetation
!         PCLI   : climatology field to use

!        OUTPUT:
!         PROW  : output row for physics

!        IMPLICIT ARGUMENTS
!        ------------------
!          see modules.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       none.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        JAOUAD BOUTAHAR *MAROC-METEO* & RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2000-03-01
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KST, KEND, KFPROMA
INTEGER_M, INTENT(IN)  :: KICLAC(KFPROMA)
REAL_B,    INTENT(IN)  :: PIVG(KFPROMA), PCLI(KFPROMA)
REAL_B,    INTENT(OUT) :: PROW(KFPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JI

!     ------------------------------------------------------------------

!*       1. CORRECTION FOR LAKE & ISLANDS
!           -----------------------------

DO JI=KST,KEND
! lakes created and identified in climatology :
  IF ( KICLAC(JI) == 1 .AND. NINT(PIVG(JI)) == NTPLAC ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
! lakes created but not identified in climatology :
  IF ( KICLAC(JI) == 1 .AND. NINT(PIVG(JI)) == NTPMER ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
! lakes identified in climatology but not created : 
  IF ( KICLAC(JI) /= 1 .AND. NINT(PIVG(JI)) == NTPLAC ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
! Island created :
  IF ( KICLAC(JI) == 2 ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
ENDDO

RETURN
END SUBROUTINE FPLAKE
