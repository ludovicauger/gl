SUBROUTINE FPTRDTOA(KFLDS,PFIELD_DEP,PFIELD_ARR)


!**** *FPTRDTOA*  - FULL-POS TRANSPOSITION.
!                   Departure geometry DM-distribution towards
!                   arrival geometry DM-distribution.

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!       *CALL* *FPTRDTOA*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT:
!          KFLDS:      number of fields to be transposed.
!          PFIELD_DEP: array with departure geometry DM-distribution.

!         OUTPUT:
!          PFIELD_ARR: array with arrival geometry DM-distribution.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        K. Yessad (CNRM/GMAP)
!        ORIGINAL : 21-Mar-2007

!     MODIFICATIONS.
!     --------------
!        P.Marguinaud : 26-Apr-2012 : Fix array dimension in call
!        R. El Khatib 17-Sep-2012 rewrite
!        R. El Khatib 12-Feb-2013 Size security check
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     End modifications
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPIB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPBLOCS_DEP,NFPROMA_DEP
USE YOMFPGIND, ONLY : NFP2SEND ,NFP2RECV ,NFPSOURCE, NFPTARGET
USE MPL_MODULE,ONLY : MPL_ALLTOALLV ,MPL_BARRIER

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFLDS
REAL(KIND=JPRB),INTENT(IN)    :: PFIELD_DEP(NFPROMA_DEP,KFLDS,NFPBLOCS_DEP)
REAL(KIND=JPRB),INTENT(OUT)   :: PFIELD_ARR(NFPROMA,KFLDS,NFPBLOCS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROC, JFP, JFLD, IOFF, ISENDS(NPROC), IRECVS(NPROC), IOFFPROC
INTEGER(KIND=JPIM) :: IBLOC, IGP, IBLS, IGPS, IFLDSCH, JCH, IFLDOFF, IFIELDS, IFLDG
INTEGER(KIND=JPIB) :: IBUFSIZE, IBUFSIZEMAX
REAL(KIND=JPRB), ALLOCATABLE :: ZBUFSEND(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZBUFRECV(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPTRDTOA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IBUFSIZEMAX=2048000000_JPIB

IF (NFPXFLD <= 0) THEN
  IFLDSCH=KFLDS
ELSE
  IFLDSCH=NFPXFLD
ENDIF

DO JCH=1,(KFLDS-1)/IFLDSCH+1

  IFLDOFF=(JCH-1)*IFLDSCH
  IFIELDS=MIN(JCH*IFLDSCH,KFLDS)-IFLDOFF

!*          1. COUNT MESSAGES TO SEND/RECV
!              ---------------------------

!J----- Mod to avoid ICE on Cray----
!J   DO JROC = 1, NPROC
!J     IF (JROC /= MYPROC) THEN
!J       ISENDS(JROC)=NFP2SEND(JROC)*IFIELDS
!J       IRECVS(JROC)=NFP2RECV(JROC)*IFIELDS
!J     ENDIF
!J   ENDDO
  DO JROC = 1, MYPROC-1
      ISENDS(JROC)=NFP2SEND(JROC)*IFIELDS
      IRECVS(JROC)=NFP2RECV(JROC)*IFIELDS
  ENDDO
  DO JROC = MYPROC+1,NPROC
      ISENDS(JROC)=NFP2SEND(JROC)*IFIELDS
      IRECVS(JROC)=NFP2RECV(JROC)*IFIELDS
  ENDDO
!J----- End of Mod ------------------
  ISENDS(MYPROC)=0
  IRECVS(MYPROC)=0

!*          2. FILL COMMUNICATION BUFFER
!              -------------------------

  ALLOCATE(ZBUFSEND(SUM(ISENDS(:))))
  ALLOCATE(ZBUFRECV(SUM(IRECVS(:))))

  IBUFSIZE=(SIZE(ZBUFSEND)+SIZE(ZBUFRECV))*JPRB
  IF (IBUFSIZE >= IBUFSIZEMAX) THEN
    WRITE(NULOUT,*) 'FPTRDTOA: IFLDSCH,IBUFSIZE,IBUFSIZEMAX = ', IFLDSCH,IBUFSIZE,IBUFSIZEMAX
    IF (NFPXFLD <= 0) THEN
      CALL ABOR1('FPTRDTOA: COMMUNICATION BUFFER TOO BIG - USE NFPXFLD')
    ELSE
      CALL ABOR1('FPTRDTOA: COMMUNICATION BUFFER TOO BIG - USE A SMALLER NFPXFLD')
    ENDIF
  ENDIF

  IOFFPROC=0
  DO JROC = 1, NPROC
    IF (JROC /= MYPROC) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JFP,IOFF,IBLOC,IGP,IFLDG)
      DO JFLD=1,IFIELDS
        IOFF=IOFFPROC+(JFLD-1)*NFP2SEND(JROC)
        IFLDG=JFLD+IFLDOFF
        DO JFP=1,NFP2SEND(JROC)
          IBLOC=(NFPSOURCE(JFP,JROC)-1)/NFPROMA_DEP+1
          IGP=NFPSOURCE(JFP,JROC)-((IBLOC-1)*NFPROMA_DEP)
          ZBUFSEND(JFP+IOFF)=PFIELD_DEP(IGP,IFLDG,IBLOC)
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
    ENDIF
    IOFFPROC=IOFFPROC+ISENDS(JROC)
  ENDDO

!*          3. ALL-TO-ALL COMMUNICATIONS
!              -------------------------

! Load imbalance absorber :
  CALL MPL_BARRIER(CDSTRING='FPTRDTOA')

  CALL MPL_ALLTOALLV(PSENDBUF=ZBUFSEND(:),KSENDCOUNTS=ISENDS(:), &
   & PRECVBUF=ZBUFRECV(:),KRECVCOUNTS=IRECVS(:),CDSTRING='FPTRDTOA:')

!*          2. DUMP COMMUNICATION BUFFER
!              -------------------------

  IOFFPROC=0
  DO JROC = 1, NPROC
    IF (JROC /= MYPROC) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JFP,IOFF,IBLOC,IGP,IFLDG)
      DO JFLD=1,IFIELDS
        IOFF=IOFFPROC+(JFLD-1)*NFP2RECV(JROC)
        IFLDG=JFLD+IFLDOFF
        DO JFP=1,NFP2RECV(JROC)
          IBLOC=(NFPTARGET(JFP,JROC)-1)/NFPROMA+1
          IGP=NFPTARGET(JFP,JROC)-((IBLOC-1)*NFPROMA)
          PFIELD_ARR(IGP,IFLDG,IBLOC)=ZBUFRECV(JFP+IOFF)
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
    ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JFP,IBLOC,IGP,IBLS,IGPS,IFLDG)
      DO JFLD=1,IFIELDS
        IFLDG=JFLD+IFLDOFF
        DO JFP=1,NFP2RECV(JROC)
          IBLS=(NFPSOURCE(JFP,JROC)-1)/NFPROMA_DEP+1
          IGPS=NFPSOURCE(JFP,JROC)-((IBLS-1)*NFPROMA_DEP)
          IBLOC=(NFPTARGET(JFP,JROC)-1)/NFPROMA+1
          IGP=NFPTARGET(JFP,JROC)-((IBLOC-1)*NFPROMA)
          PFIELD_ARR(IGP,IFLDG,IBLOC)=PFIELD_DEP(IGPS,IFLDG,IBLS)
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
    ENDIF
    IOFFPROC=IOFFPROC+IRECVS(JROC)
  ENDDO

  DEALLOCATE(ZBUFSEND)
  DEALLOCATE(ZBUFRECV)

ENDDO

! ---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPTRDTOA',1,ZHOOK_HANDLE)
END SUBROUTINE FPTRDTOA
