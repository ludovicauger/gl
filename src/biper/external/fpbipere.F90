SUBROUTINE FPBIPERE(KDLUX,KDGUX,KDLON,KDGL,KNUBI,KD1,PGPBI,KDADD,LDZON)

#ifdef DOC

!****   *FPBIPERE*  - Full-POS interface for double periodicisation

!   purpose  :
!   --------
!     To bi-periodicise the post-processed fields, or just fill the extension zone
!      with the mean value of C+I area
!

!**   INTERFACE.
!     ----------
!         *CALL*   *FPBIPERE*(KDLUX,KDGUX,KDLON,KDGL,KNUBI,KD1,PGPBI,KDADD,LDZON)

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-07-18
!        Modified : 
!          R. El Khatib : 95-12-28 Possibility to just fill E area
!                                  with the mean value of C+I area
!          R. El Khatib : 01-08-07 Pruning options
!          M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!          F. Taillefer : 04-10-21 Add LDZON
!          A. Stanesic  : 28-03-08: KDADD - test of externalized biper.
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE ESPLINE_MOD
USE ESMOOTHE_MOD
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
REAL(KIND=JPRB) :: ZGPBI(KDLON+KDADD,KNUBI,KDGL+KDADD)
INTEGER(KIND=JPIM) :: IND, ISTAE, JGL, JLON, JNUBI

LOGICAL         :: LLZON
REAL(KIND=JPRB) :: ZALFA
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!     ------------------------------------------------------------------
!*         1. PREPARE INPUT ARRAY
!             ------------------

IF (LHOOK) CALL DR_HOOK('FPBIPERE',0,ZHOOK_HANDLE)

LLZON=.FALSE.
IF(PRESENT(LDZON)) LLZON=LDZON
IF(LLZON) THEN
  IND=KDLON
ELSE
  IND=KDLUX
ENDIF

DO JNUBI=1,KNUBI
  ISTAE=0
  DO JGL=1,KDGUX
    DO JLON=1,KDLUX
      ZGPBI(JLON,JNUBI,JGL)=PGPBI(ISTAE+JLON,JNUBI)
    ENDDO
    ISTAE=ISTAE+IND
  ENDDO
ENDDO 

!     ------------------------------------------------------------------
!*         2. DOUBLY-PERIODICISE OR FILL EXTENSION ZONE
!             -----------------------------------------

ZALFA = 0.0_JPRB
CALL ESPLINE(1,KDLON,1,KDGL,KDLUX,KDGUX,1,KDLON+KDADD,1,KDGL+KDADD,KNUBI,ZGPBI,&
 & ZALFA,.TRUE.,.TRUE.,KDADD)

CALL ESMOOTHE(1,KDLON,1,KDGL,KDLUX,KDGUX,1,KDLON+KDADD,1,KDGL+KDADD,KNUBI,ZGPBI,&
 & .TRUE.,.TRUE.)

!*         3. RE-ARRANGE OUTPUT ARRAY
!             -----------------------

DO JNUBI=1,KNUBI 
  ISTAE=0
  DO JGL=1,KDGL+KDADD
    DO JLON=1,KDLON+KDADD
      PGPBI(ISTAE+JLON,JNUBI)=ZGPBI(JLON,JNUBI,JGL)
    ENDDO
    ISTAE=ISTAE+KDLON+KDADD
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPBIPERE',1,ZHOOK_HANDLE)
END SUBROUTINE FPBIPERE
