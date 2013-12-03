SUBROUTINE FPBIPERE(KDLUX,KDGUX,KDLON,KDGL,KNUBI,KD1,PGPBI,KDADD,LDZON, &
 & LDBOYD, KDBOYD, PLBOYD, PBIPOUT)

!****   *FPBIPERE*  - Full-POS interface for double periodicisation

!   purpose  :
!   --------
!     To bi-periodicise the post-processed fields, or just fill the extension zone
!      with the mean value of C+I area

!**   INTERFACE.
!     ----------
!         *CALL*   *FPBIPERE*(...)

!        EXPLICIT ARGUMENTS
!        --------------------
!         KDLUX : upper bound for the x (or longitude) dimension of  C U I.
!         KDGUX : upper bound for the y (or latitude) dimension of  C U I.
!         KDLON : upper bound for the x (or longitude) dimension of the gridpoint array on C U I U E
!         KDGL  : upper bound for the y (or latitude) dimension of the gridpoint array on C U I U E
!         KNUBI : number of horizontal fields to doubly-periodicise.
!         KD1   : dimension of input/output array
!         PGPBI : input/output gridpoint array on C U I U E.
!         LDZON : .true. if input grid on C U I U E (.false. if C U I)
!         KDADD : 1 to test biperiodiz.
!         LDBOYD: perform boyd periodization (inside C U I)
!         KDBOYD: array containing dimensions of boyd domain
!         PLBOYD: scalar parameter for boyd (variable L in paper)
!         PBIPOUT : output biperiodic data

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        ESPLINE  spline extension
!        ESMOOTHE smoothing across to get isotropy.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!      F. Taillefer : 04-10-21 Add LDZON
!      A. Stanesic  : 28-03-08: KDADD - test of externalized biper.
!      D. Degrauwe  : feb 2012 Boyd periodization
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE ESPLINE_MOD
USE ESMOOTHE_MOD
USE EWINDOWE_MOD
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNUBI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KD1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDADD
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPBI(KD1,KNUBI) 
LOGICAL, OPTIONAL ,INTENT(IN)    :: LDZON
LOGICAL           ,INTENT(IN) ,OPTIONAL :: LDBOYD
INTEGER(KIND=JPIM),INTENT(IN) ,OPTIONAL :: KDBOYD(6)
REAL(KIND=JPRB)   ,INTENT(IN) ,OPTIONAL :: PLBOYD
REAL(KIND=JPRB)   ,INTENT(OUT),OPTIONAL :: PBIPOUT(:,:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZGPBI(:,:,:)
INTEGER(KIND=JPIM) :: IND, ISTAE, JGL, JLON, JNUBI, ILONF, ILATF, IBWX, IBWY
INTEGER(KIND=JPIM) :: IBWXH, IBWYH, IND1, IDLON,IDGL
INTEGER(KIND=JPIM) :: ILONI(KDLON), ILATI(KDGL)
INTEGER(KIND=JPIM) :: IDLUN, IDGUN, IDLUX, IDGUX, IBWXO, IBWYO, ILEN
LOGICAL         :: LLZON, LLBOYD, LLARGER
! LLARGER : .T. if the input domain contains a window (new style)
! LLARGER IMPLIES BOYD's biper !
REAL(KIND=JPRB) :: ZALFA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPBIPERE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*         0. SETUP
!             -----

LLBOYD=.FALSE.
IF (PRESENT(LDBOYD)) LLBOYD=LDBOYD

LLZON=.FALSE.
IF(PRESENT(LDZON)) LLZON=LDZON

IBWX=0
IBWY=0
IF (LLBOYD) THEN
  IF (.NOT.PRESENT(KDBOYD)) CALL ABOR1('FPBIPERE: Boyd periodization requires KDBOYD argument')
  IF (.NOT.PRESENT(PLBOYD)) CALL ABOR1('FPBIPERE: Boyd periodization requires PLBOYD argument')
  LLZON=.TRUE.
  IBWX=KDBOYD(3)
  IBWY=KDBOYD(6)
ENDIF

IF (PRESENT(PBIPOUT)) THEN
  LLARGER=(KD1 > SIZE(PBIPOUT,1))
ELSE
  LLARGER=.FALSE.
ENDIF

!*         1. PREPARE INPUT ARRAY
!             -------------------

IF (LLARGER) THEN
! Keep the large window
  ALLOCATE(ZGPBI(KDLUX+2*IBWX+2*(KDLON-KDLUX)+KDADD,KNUBI,KDGUX+2*IBWY+2*(KDGL-KDGUX)+KDADD))
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JNUBI,ISTAE,JGL,JLON)
  DO JNUBI=1,KNUBI
    ISTAE=0
    DO JGL=1,KDGUX+2*(IBWY+KDGL-KDGUX)
      DO JLON=1,KDLUX+2*(IBWX+KDLON-KDLUX)
        ZGPBI(JLON,JNUBI,JGL)=PGPBI(ISTAE+JLON,JNUBI)
      ENDDO
      ISTAE=ISTAE+KDLUX+2*(IBWX+KDGL-KDGUX)
    ENDDO
  ENDDO 
!$OMP END PARALLEL DO
ELSE
  ALLOCATE(ZGPBI(KDLON+KDADD,KNUBI,KDGL+KDADD))
  IF(LLZON) THEN
!   Copy C+I+E
    IND=KDLON
  ELSE
!   Copy C+I
    IND=KDLUX
  ENDIF
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JNUBI,ISTAE,JGL,JLON)
  DO JNUBI=1,KNUBI
    ISTAE=0
    DO JGL=1,KDGUX
      DO JLON=1,KDLUX
        ZGPBI(JLON,JNUBI,JGL)=PGPBI(ISTAE+JLON,JNUBI)
      ENDDO
      ISTAE=ISTAE+IND
    ENDDO
  ENDDO 
!$OMP END PARALLEL DO
ENDIF

!     ------------------------------------------------------------------
!*         2. DOUBLY-PERIODICISE OR FILL EXTENSION ZONE
!             -----------------------------------------

IF (LLARGER) THEN
  IBWXO=2*IBWX+(KDLON-KDLUX)
  IBWYO=2*IBWY+(KDGL-KDGUX)
  IDLUN=IBWXO+1
  IDGUN=IBWYO+1
  IDLUX=KDLON
  IDGUX=KDGL
  CALL EWINDOWE(IDLUN,IDLUX,IBWXO,IDGUN,IDGUX,IBWYO,ZGPBI,PLBOYD,.TRUE.,.TRUE.)
ELSEIF (LLBOYD) THEN
    CALL EWINDOWE(KDBOYD(1),KDBOYD(2),KDBOYD(3),KDBOYD(4),KDBOYD(5),KDBOYD(6),ZGPBI,&
     & PLBOYD,.TRUE.,.TRUE.)
ELSE
  ZALFA = 0.0_JPRB
  CALL ESPLINE(1,KDLON,1,KDGL,KDLUX,KDGUX,1,KDLON+KDADD,1,KDGL+KDADD,KNUBI,ZGPBI,&
   & ZALFA,.TRUE.,.TRUE.,KDADD)
  CALL ESMOOTHE(1,KDLON,1,KDGL,KDLUX,KDGUX,1,KDLON+KDADD,1,KDGL+KDADD,KNUBI,ZGPBI,&
   & .TRUE.,.TRUE.)
ENDIF

!*         3. RE-ARRANGE OUTPUT ARRAY
!             -----------------------

IF (LLARGER) THEN
! Remove sides zone on left/lower side
  IBWXO=2*IBWX+(KDLON-KDLUX)
  IBWYO=2*IBWY+(KDGL-KDGUX)
  ILEN=KDLON*KDGL
  DO JLON=1+IBWXO,KDLON+IBWXO
    ILONF=MODULO(JLON-1-IBWX-(KDLON-KDLUX),KDLON)+1
    ILONI(ILONF)=JLON
  ENDDO
  DO JGL=1+IBWYO,KDGL+IBWYO
    ILATF=MODULO(JGL-1-IBWY-(KDGL-KDGUX),KDGL)+1
    ILATI(ILATF)=JGL
  ENDDO
  IF (PRESENT(PBIPOUT)) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JNUBI,JLON,JGL,IND)
    DO JNUBI=1,KNUBI
      DO JGL=1,KDGL
        DO JLON=1,KDLON
          IND=KDLON*(JGL-1)+JLON
          PBIPOUT(IND,JNUBI)=ZGPBI(ILONI(JLON),JNUBI,ILATI(JGL))
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JNUBI,JLON,JGL,IND)
    DO JNUBI=1,KNUBI
      DO JGL=1,KDGL
        DO JLON=1,KDLON
          IND=KDLON*(JGL-1)+JLON
          PGPBI(IND,JNUBI)=ZGPBI(ILONI(JLON),JNUBI,ILATI(JGL))
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ELSE
  IDLON=KDLON
  IDGL =KDGL
  IF (PRESENT(PBIPOUT)) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JNUBI,ISTAE,JGL,JLON)
    DO JNUBI=1,KNUBI 
      ISTAE=0
      DO JGL=1,IDGL
        DO JLON=1,IDLON
          PBIPOUT(ISTAE+JLON,JNUBI)=ZGPBI(JLON,JNUBI,JGL)
        ENDDO
        ISTAE=ISTAE+IDLON
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JNUBI,ISTAE,JGL,JLON)
    DO JNUBI=1,KNUBI 
      ISTAE=0
      DO JGL=1,IDGL
        DO JLON=1,IDLON
          PGPBI(ISTAE+JLON,JNUBI)=ZGPBI(JLON,JNUBI,JGL)
        ENDDO
        ISTAE=ISTAE+IDLON
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ENDIF

DEALLOCATE(ZGPBI)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPBIPERE',1,ZHOOK_HANDLE)
END SUBROUTINE FPBIPERE
