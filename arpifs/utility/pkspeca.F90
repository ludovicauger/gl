SUBROUTINE PKSPECA(PSPEC,KFIELDG)

!**** *PKSPECA*  - PACK SPECTRAL DATA THROUGH ARPEGE FILE

!     PURPOSE.
!     --------
!        To pack model spectral fields by writing to, then reading from a
!         file ARPEGE
!        In SM version : loop on all fields to write & read back
!        In DM version : Fields are distributed between the processors ; 
!        Each processor performs its own loop on fields to write & read back
!        on a local file.

!**   INTERFACE.
!     ----------
!       *CALL* *PKSPECA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        PSPEC   : (Local) spectral fields array
!        KFIELDG : Number of fields in PSPEC

!        IMPLICIT ARGUMENTS
!        --------------------
!        None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-16 No I/O in packing ; (LELAM and NGRSP) moved to PRESPFPOS
!      Modified : 01-03-20 S. Ivatek-Sahdan call DIWRSPE -> call DIWRSPE0
!                                         & call DISSPEC -> call DISSPEC0
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!      R. El Khatib & O.Spaniel : B_level + fullpos inline, correction
!      R. El Khatib, thanks to Alex Deckmin 12-Jan-2009 Bugfix for large
!                    number of mpi tasks
!      R. El Khatib 07-Aug-2009 Bugfix for GRIB 1 encoding
!      R. El Khatib 25-Mar-2010 Reduce communications overhead
!      P.Marguinaud 28-May-2010 Change SUMPIOH interface
!      P.Marguinaud 11-Sep-2012 Use DIWRSPEC_MOD instead of DIWRSPE0
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NSCRTCH
USE YOMDIM   , ONLY : YRDIM
USE YOMOPH   , ONLY : YROPH
USE YOMMP0   , ONLY : NPRTRW, MYPROC, MYSETW, MYSETV
USE YOMMP    , ONLY : YRMP
USE DIWRSPEC_MOD, ONLY : DIWRSPEC_RECV, DIWRSPEC_SEND

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDG 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPEC(YRDIM%NSPEC2,KFIELDG) 
INTEGER(KIND=JPIM), PARAMETER :: JPFAOVRSZ=2

REAL(KIND=JPRB) :: ZVALCO(YRDIM%NSPEC2G+JPFAOVRSZ), ZSPFILE(1,YRDIM%NSEFRE), ZBUF1(1,YRDIM%NSPEC2G)

REAL(KIND=JPRB), ALLOCATABLE :: ZSPECBUF(:,:)

INTEGER(KIND=JPIM) :: IFIELDS, IREP, ISPN, ISPX, JF, JS, INBARI, INOMA, ILONGA
INTEGER(KIND=JPIM) :: INGRIB, INBPDG, INBCSP, ISTRON, IPUILA, IDMOPL
INTEGER(KIND=JPIM) :: INFD(NPRTRW), IFLDOFF(NPRTRW), IST, IEND, IOPROC, JSETW
INTEGER(KIND=JPIM) :: INUM
LOGICAL :: LLC


CHARACTER(LEN=16) :: CLSCRTCH, CLNOMA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "disspec0.intfb.h"
#include "spreord.intfb.h"
#include "set2pe.intfb.h"
#include "sumpioh.intfb.h"

!     IFIELDS  : Number of fields packed by MYPROC
!     ZSPECBUF : Spectral BUFFER array (NOT global but sized as global)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PKSPECA',0,ZHOOK_HANDLE)
ASSOCIATE(NSEFRE=>YRDIM%NSEFRE, NSPEC2=>YRDIM%NSPEC2, NSPEC2G=>YRDIM%NSPEC2G, &
 & NPOSSP=>YRMP%NPOSSP, &
 & CNMCA=>YROPH%CNMCA)
!     ------------------------------------------------------------------

!*       1.1 DISTRIBUTE FIELDS
!            -----------------

LLC=.FALSE.
INUM=1

CALL SUMPIOH(NPRTRW,NPRTRW,KFIELDG,INFD,IFLDOFF)

!*       1.2 MAKE AN ARPEGE FILE ENVIRONMENT
!            -------------------------------

!*       1.3.1 Send fields I do not pack

DO JSETW=1,NPRTRW
  IF (INFD(JSETW) > 0 .AND. JSETW /= MYSETW) THEN
    CALL SET2PE(IOPROC,0,0,JSETW,MYSETV)
    IST=IFLDOFF(JSETW)+1
    IEND=IFLDOFF(JSETW)+INFD(JSETW)
    CALL DIWRSPEC_SEND (IOPROC, INFD(JSETW), PSPEC(:,IST:IEND))
  ENDIF
ENDDO

!*       1.3 PACK DATA
!            ---------

!*       1.3.2 For my fields : receive, pack and send them back

IFIELDS=INFD(MYSETW)
IF (IFIELDS > 0) THEN
  ALLOCATE(ZSPECBUF(NSPEC2G,IFIELDS))
  IST=IFLDOFF(MYSETW)+1
  IEND=IFLDOFF(MYSETW)+IFIELDS
  ISPN=NPOSSP(MYSETW)
  ISPX=NPOSSP(MYSETW+1)-1
  DO JF=1,IFIELDS
    DO JS=ISPN,ISPX
      ZSPECBUF(JS,JF)=PSPEC(JS-ISPN+1,IFLDOFF(MYSETW)+JF)
    ENDDO
  ENDDO
  CALL DIWRSPEC_RECV (IFIELDS, ZSPECBUF)
  INBARI=0
  CALL FANOUV(IREP,NSCRTCH,.FALSE.,CLSCRTCH,'NEW',.TRUE.,.TRUE.,1,1,INBARI,CNMCA)  
  CALL FAVEUR(IREP,NSCRTCH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
  IF (.NOT.(INGRIB==-1 .OR. INGRIB==3)) THEN
    DO JF=1,IFIELDS
      ZBUF1(1,:)=ZSPECBUF(:,JF)
      CALL SPREORD(1,ZSPFILE,ZBUF1,.FALSE.)
      CALL FACOND(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA)  
      CALL FADECO(IREP,NSCRTCH,'S',0,'FIELD',.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA,ZSPFILE)  
      CALL SPREORD(1,ZSPFILE,ZBUF1,.TRUE.)
      ZSPECBUF(:,JF)=ZBUF1(1,:)
    ENDDO
  ELSE
    DO JF=1,IFIELDS
      CALL FACOND(IREP,NSCRTCH,'S',0,'FIELD',ZSPECBUF(1,JF),.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA)
      CALL FADECO(IREP,NSCRTCH,'S',0,'FIELD',.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA,ZSPECBUF(1,JF))
    ENDDO
  ENDIF
  CALL FAIRNO(IREP,NSCRTCH,'DELETE')
  CALL DISSPEC0(MYPROC,MYSETV,1,0,NSPEC2G,IFIELDS,NPOSSP,NPRTRW,ZSPECBUF,LLC,INUM)
  DO JF=1,IFIELDS
    DO JS=ISPN,ISPX
      PSPEC(JS-ISPN+1,IFLDOFF(MYSETW)+JF)=ZSPECBUF(JS,JF)
    ENDDO
  ENDDO
  DEALLOCATE(ZSPECBUF)
ENDIF

!*       1.3.3 Receive back fields I have not packed

DO JSETW=1,NPRTRW
  IF (INFD(JSETW) > 0 .AND. JSETW /= MYSETW) THEN
    CALL SET2PE(IOPROC,0,0,JSETW,MYSETV)
    IST=IFLDOFF(JSETW)+1
    IEND=IFLDOFF(JSETW)+INFD(JSETW)
    CALL DISSPEC0(IOPROC,MYSETV,1,1,NSPEC2,INFD(JSETW),NPOSSP,NPRTRW, &
     & PSPEC(:,IST:IEND),LLC,INUM)
  ENDIF
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PKSPECA',1,ZHOOK_HANDLE)

END SUBROUTINE PKSPECA
