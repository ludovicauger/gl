SUBROUTINE ECOMMJBBAL(KLEV,KSMAX,KSPEC2,PFACT,PSDIV,PSTPS,PSHUM)

!**** *ECOMMJBBAL* Communicates GSA data

!**   Interface.
!     ----------
!        *CALL* *ECOMMJBBAL(..)

!     Explicit arguments : PFACT,PSDIV,PSTPS,PSHUM - data
!     -------------------- KLEV,KSMAX,KSPEC2  - dimensions
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Siroka *GMAP/EXT* after COMMJBBAL

!     Modifications.
!     --------------
!        Original: 98-04-21
!        C. Fischer01-03-16 new mpl message passing
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   29-Sep-2010 phaising CY37
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYPROC
USE YOMTAG   , ONLY : MTAGFCE
USE MPL_MODULE, ONLY: MPL_BROADCAST

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFACT(KSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSDIV(KLEV,KLEV,0:KSMAX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSTPS(KLEV+1,2*KLEV,0:KSMAX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSHUM(KLEV,3*KLEV+1,0:KSMAX) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZBUF(:)

INTEGER(KIND=JPIM) :: IBFLENR, IOFF, IOMASTER,&
 & ISZD, ISZF, ISZH, ISZT, ITAG1  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOMMJBBAL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IBFLENR=KSPEC2+KLEV*KLEV*(KSMAX+1)+(KLEV+1)*(2*KLEV)*(KSMAX+1)&
 & +KLEV*(3*KLEV+1)*(KSMAX+1)  
ALLOCATE(ZBUF(IBFLENR))

ISZF = SIZE(PFACT)
ISZD = SIZE(PSDIV)
ISZT = SIZE(PSTPS)
ISZH = SIZE(PSHUM)

IOMASTER = 1
ITAG1 = MTAGFCE+2

IF (MYPROC == IOMASTER) THEN

  IOFF = 0
  ZBUF(IOFF+1:IOFF+ISZF) = PFACT(:)
  IOFF = IOFF+ISZF
  ZBUF(IOFF+1:IOFF+ISZD) =RESHAPE(PSDIV,SHAPE(ZBUF(IOFF+1:IOFF+ISZD)))
  IOFF = IOFF+ISZD
  ZBUF(IOFF+1:IOFF+ISZT) =RESHAPE(PSTPS,SHAPE(ZBUF(IOFF+1:IOFF+ISZT)))
  IOFF = IOFF+ISZT
  ZBUF(IOFF+1:IOFF+ISZH) =RESHAPE(PSHUM,SHAPE(ZBUF(IOFF+1:IOFF+ISZH)))
  IOFF = IOFF+ISZH

  IF(IOFF /= IBFLENR) THEN
    WRITE(NULOUT,*)' ECOMMJBBAL: IOFF /= IBFLENR ',IOFF,IBFLENR
    CALL ABOR1('ECOMMJBBAL: IOFF /= IBFLENR ')
  ENDIF

ENDIF

CALL MPL_BROADCAST(ZBUF(1:IBFLENR),KROOT=IOMASTER,KTAG=ITAG1, &
 & CDSTRING='ECOMMJBBAL:')  

IF (MYPROC /= IOMASTER) THEN
  IOFF = 0
  PFACT(:) = ZBUF(IOFF+1:IOFF+ISZF)
  IOFF = IOFF+ISZF
  PSDIV(:,:,:) =RESHAPE(ZBUF(IOFF+1:IOFF+ISZD),SHAPE(PSDIV))
  IOFF = IOFF+ISZD
  PSTPS(:,:,:) =RESHAPE(ZBUF(IOFF+1:IOFF+ISZT),SHAPE(PSTPS))
  IOFF = IOFF+ISZT
  PSHUM(:,:,:) =RESHAPE(ZBUF(IOFF+1:IOFF+ISZH),SHAPE(PSHUM))
  IOFF = IOFF+ISZH
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOMMJBBAL',1,ZHOOK_HANDLE)
END SUBROUTINE ECOMMJBBAL
