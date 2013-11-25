SUBROUTINE DILATB(KM,KNSMAX,KNSMIN,KNSLIM,KULCONT,LDOPT_NSLIM,PALPHA,CLNAME, &
 & PSTRET,LDIMST,KNIMES,KFACTM,KULOUT)

!**** *DILATB* - Writes dilatation matrix.

!      Purpose.
!      --------
!               Writes dilatation matrix for schmidt transform.

!**    Interface.
!      ----------
!         *CALL *DILATB(...)

!      Explicit Arguments :
!      --------------------
!           INPUT:
!            KM          - Zonal wave number
!            KNSMAX      - Larger truncation
!            KNSMIN      - Smaller truncation
!            KNSLIM      - Intermediate truncation for optimisations.
!            KULCONT     - Logical unit for matrixes
!            LDOPT_NSLIM - If T, do not write article WNUC.
!            PALPHA      - Contraction matrix "alpha" (:,:,0) and dilatation matrix "beta" (:,:,1).
!            PSTRET       - Stretching factor
!            LDIMST       - Option of statistics prints when closing
!                            files containing dilatation matrices.
!            KNIMES       - Mail level for this file.
!            KFACTM       - Multiplication factor for this file.
!            CLNAME       - file name
!            KULOUT       - Logical unit number for listing

!      Implicit arguments :
!      --------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------
!         Arpege note 19 (in French).

!      Externals.
!      ----------
!         Calls MXMAOP, LFIECR.
!         Is called by SUDIL.

!      Author.
!      -------
!         Michel Rochas, DMN (originally in DILAT).

!      Modifications.
!      --------------
!        Original : 91-01-28.
!        =07-08-91= Philippe Courtier. Changes Leg. polynomials mapping
!        K. YESSAD: 93-05-11 : cleaning, comments put into English.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad: Aug 2005 : A-level distribution of conf 911. 
!                              Move code in DILATB.
!        K. Yessad (June 2009): externalisation.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KM
INTEGER(KIND=JPIM),INTENT(IN) :: KNSMAX
INTEGER(KIND=JPIM),INTENT(IN) :: KNSMIN
INTEGER(KIND=JPIM),INTENT(IN) :: KNSLIM
INTEGER(KIND=JPIM),INTENT(IN) :: KULCONT(0:1)
LOGICAL           ,INTENT(IN) :: LDOPT_NSLIM
REAL(KIND=JPRB)   ,INTENT(IN) :: PALPHA(KNSMAX-KM+1,KNSMIN-KM+1,0:1)
CHARACTER(LEN=*)  ,INTENT(IN) :: CLNAME(0:1)
REAL(KIND=JPRB),   INTENT(IN) :: PSTRET
LOGICAL,           INTENT(IN) :: LDIMST
INTEGER(KIND=JPIM),INTENT(IN) :: KNIMES
INTEGER(KIND=JPIM),INTENT(IN) :: KFACTM
INTEGER(KIND=JPIM),INTENT(IN) :: KULOUT

!     ------------------------------------------------------------------

CHARACTER (LEN = 16) :: CLDILA

INTEGER(KIND=JPIM) :: IREP, INAR, INARI, JI, JN2

LOGICAL :: LLEXIST(0:1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DILATB',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*        2. Writes matrix on LFI files.
!            ---------------------------

DO JI=0,1
  INQUIRE(FILE=CLNAME(JI),EXIST=LLEXIST(JI))
  IF (.NOT.LLEXIST(JI)) THEN
    INARI=0
    IF (KNSLIM < KNSMAX .AND. .NOT.LDOPT_NSLIM) THEN
      INAR=2*(KNSMIN+1)
    ELSE
      INAR=KNSMIN+1
    ENDIF
    CALL LFIAFM(IREP,KULCONT(JI),KFACTM)
    CALL LFIOUV(IREP,KULCONT(JI),.TRUE.,CLNAME(JI),'UNKNOWN',.TRUE.,LDIMST,KNIMES,INAR,INARI)
    CALL LFIINTECR(IREP,KULCONT(JI),'NSMIN',KNSMIN,1)
    CALL LFIINTECR(IREP,KULCONT(JI),'NSMAX',KNSMAX,1)
    IF (KNSLIM <= KNSMAX) CALL LFIINTECR(IREP,KULCONT(JI),'NSLIM',KNSLIM,1)
    CALL LFIECR(IREP,KULCONT(JI),'RSTRET',PSTRET,1)
  ENDIF
ENDDO

WRITE (CLDILA,'(A,I5.4)') 'WNUM',KM
IF (KNSLIM >= KNSMAX) THEN
  DO JI=0,1
    CALL LFIECR(IREP,KULCONT(JI),CLDILA,PALPHA(:,:,JI),(KNSMIN+1-KM)*(KNSMAX+1-KM))
  ENDDO
ELSE
  DO JI=0,1
    CALL LFIECR(IREP,KULCONT(JI),CLDILA, &
     & PALPHA(1:KNSLIM+1-KM,1:KNSMIN+1-KM,JI),(KNSMIN+1-KM)*(KNSLIM+1-KM))
  ENDDO
  IF (.NOT.LDOPT_NSLIM) THEN
    WRITE (CLDILA,'(A,I5.4)') 'WNUC',KM
    DO JI=0,1
      CALL LFIECR(IREP,KULCONT(JI),CLDILA, &
      & PALPHA(KNSLIM+2-KM:KNSMAX+1-KM,1:KNSMIN+1-KM,JI),(KNSMIN+1-KM)*(KNSMAX-KNSLIM))
    ENDDO
  ENDIF
ENDIF

! special diagnostics:
IF (KNSMAX <= 21) THEN
  WRITE(KULOUT,'(A,I4,A)') ' ZONAL WAVE NUMBER ',KM,' ZALPHA '
  DO JN2=1,KNSMIN-KM+1
    WRITE(KULOUT,'(22(1X,E10.3))') PALPHA(1:KNSMAX-KM+1,JN2,0)
  ENDDO
  WRITE(KULOUT,'(A,I4,A)') ' ZONAL WAVE NUMBER ',KM,' ZBETA '
  DO JN2=1,KNSMIN-KM+1
    WRITE(KULOUT,'(22(1X,E10.3))') PALPHA(1:KNSMAX-KM+1,JN2,1)
  ENDDO
ENDIF
IF (KNSMAX == 159) THEN
  WRITE(KULOUT,'(A,I4,A)') ' ZONAL WAVE NUMBER ',KM,' ZALPHA '
  DO JN2=1,KNSMIN-KM+1,2
    WRITE(KULOUT,'(22(1X,E10.3))') PALPHA(1:KNSMAX-KM+1:2,JN2,0)
  ENDDO
  WRITE(KULOUT,'(A,I4,A)') ' ZONAL WAVE NUMBER ',KM,' ZBETA '
  DO JN2=1,KNSMIN-KM+1,2
    WRITE(KULOUT,'(22(1X,E10.3))') PALPHA(1:KNSMAX-KM+1:2,JN2,1)
  ENDDO
ENDIF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DILATB',1,ZHOOK_HANDLE)
END SUBROUTINE DILATB

