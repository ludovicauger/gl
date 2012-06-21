SUBROUTINE DISSTDC(KM,KNSMAX,KNCMAX,CDMAT,PSPEC)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDISTSTDC
USE YOMCT0   , ONLY : NPROC
USE YOMOP    , ONLY : NADCIO
USE MPL_MODULE

#ifdef DOC

!**** *DISSTDC*  - SEND OR RECEIVE MATDILA MATCONT        

!     Purpose.
!     --------
!           MATDILA MATCONT  file.

!**   Interface.
!     ----------
!        *CALL* *DISSTDC(.....)*

!        Explicit arguments :
!        --------------------
!        ** INPUT:
!         KM      : zonal wave number.
!         KNSMAX  : lower truncation.
!         KNCMAX  : upper truncation.
!         CDMAT   : name of the file containing the matrixes.

!        ** INPUT/OUTPUT:
!         PSPEC   : array containing matrix coefficients.

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        D.Dent     : 00-09-01  MPE to MPL conversion
!        Modified by K. YESSAD 00-01-10: bugfix for "dm 1 proc".
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDMAT 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPEC((KNSMAX+1)*(KNCMAX+1)) 
! * INPUT/OUTPUT:
CHARACTER (LEN = 11) ::  CLNAME

INTEGER(KIND=JPIM) :: IB, ILEN, IMLEN, ISND, ITAG

LOGICAL :: LLEXIST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('DISSTDC',0,ZHOOK_HANDLE)
IF (NPROC > 1) THEN

! --- this part is probably still bugged ---

  WRITE(NULOUT,'("DISTRIBUTE STRETCHED DATA FROM ARPEGE FILES")')

  WRITE(CLNAME,'(A,I4.4)') CDMAT,KM
  INQUIRE(FILE=CLNAME,EXIST=LLEXIST)

  IF (NADCIO(2,KM) == MYPROC) THEN
    IF (.NOT.LLEXIST) THEN
      IMLEN= (KNSMAX+1-KM)*(KNCMAX+1-KM)
      IF (IMLEN > 0.AND.NPROC > 1) THEN
        IB=NADCIO(1,KM)
        CALL SET2PE(ISND,0,0,MYPROC,IB)
        ITAG=MTAGDISTSTDC
        CALL MPL_RECV(PSPEC(1:IMLEN),KTAG=ITAG, &
         & KOUNT=ILEN,CDSTRING='DISSTDC:')  
        IF (ILEN /= IMLEN) THEN
          CALL ABOR1('DISSTDC: INVALID RECEIVE MESSAGE LENGHT')
        ENDIF
      ENDIF
    ENDIF

  ELSE

    IF (LLEXIST) THEN
      IB=NADCIO(1,KM)
      CALL SET2PE(ISND,0,0,MYPROC,IB)
      IMLEN= (KNSMAX+1-KM)*(KNCMAX+1-KM)
      IF (IMLEN > 0.AND.NPROC > 1) THEN
        ITAG=MTAGDISTSTDC+KM*NPROC+ISND
        CALL MPL_SEND(PSPEC(1:IMLEN),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
         & CDSTRING='DISSTDC:')  
      ENDIF
    ENDIF
  ENDIF

ELSE

! --- this routine does nothing in this case ---

ENDIF

IF (LHOOK) CALL DR_HOOK('DISSTDC',1,ZHOOK_HANDLE)
END SUBROUTINE DISSTDC
