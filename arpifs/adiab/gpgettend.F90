SUBROUTINE GPGETTEND(LDFIRST,KST,KEND,PEXTRA,KLEVX,KFLDX &
 &,PUP9,PVP9,PTP9)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA 
USE YOMPHY2  , ONLY : TSPHY

#ifdef DOC
!**** *GPGETTEND - get dynam. tendencies from extra fields buffer

!     Purpose. get dynam. tendencies in extra fields buffer
!     -------- 

!**   Interface.
!     ----------
!        *CALL* *GPGETTEND(...)*

!        Explicit arguments : see CPGLAG, all names the same
!        -------------------- except for DOCTOR norm modifications

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Nils Wedi  *ECMWF*

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
LOGICAL,INTENT(IN)   :: LDFIRST
INTEGER_M,INTENT(IN) :: KST
INTEGER_M,INTENT(IN) :: KEND
REAL_B,INTENT(IN)    :: PEXTRA(NPROMA,KLEVX,KFLDX)
INTEGER_M,INTENT(IN) :: KLEVX
INTEGER_M,INTENT(IN) :: KFLDX

! * OUTPUT:
REAL_B,INTENT(OUT) :: PUP9(NPROMA,KLEVX)
REAL_B,INTENT(OUT) :: PVP9(NPROMA,KLEVX)
REAL_B,INTENT(OUT) :: PTP9(NPROMA,KLEVX)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF,IFLD

!     ------------------------------------------------------------------

IF( KLEVX /= NFLEVG ) THEN
  CALL ABOR1('GPGETTEND: KLEVX /= NFLEVG')
ENDIF

IF(.NOT.LDFIRST) THEN
  IFLD=1
  PUP9(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  IFLD=IFLD+1
  PVP9(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  IFLD=IFLD+1
  PTP9(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  IFLD=IFLD+1
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGETTEND
