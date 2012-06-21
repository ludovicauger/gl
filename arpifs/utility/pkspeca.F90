SUBROUTINE PKSPECA(PSPEC,KFIELDG)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NSCRTCH  ,NULOUT
USE YOMDIM   , ONLY : NSPEC2   ,NSPEC2G  ,NSEFRE
USE YOMLAP   , ONLY : NSPINDX
USE YOMOP    , ONLY : CNMCA
USE YOMCT0   , ONLY : LMESSP   ,NPROC    ,LOUTPUT   ,LELAM
USE YOMMPG   , ONLY : NPOSSP
USE YOMMP    , ONLY : MYPROC   ,MYSETA
USE YEMCT0   , ONLY : NGRSP

#ifdef DOC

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 98-02-11 R. El Khatib Restructuration & DM version
!        Modified : 98-12-31 R. El Khatib Additive arguments to NEWFA
!        Modified : 99-07-21 R. El Khatib less arguments to NEWFA
!        Modified : 00-04-19 J.Vivoda do not call routine if LELAM and NGRSP=0
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN)    :: KFIELDG
REAL_B,    INTENT(INOUT) :: PSPEC(NSPEC2,KFIELDG)

CHARACTER*16 CLSCRTCH
INTEGER_M :: IASPIO(KFIELDG)
INTEGER_M :: IDATE(11)
REAL_B :: ZSPFILE(NSEFRE)

REAL_B, ALLOCATABLE :: ZSPECBUF(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIELDS, IREP, ISPN, ISPX, JF, JS


!     IASPIO(j): Processor number which packs fields #j
!     IFIELDS  : Number of fields packed by MYPROC
!     ZSPECBUF : Spectral BUFFER array (NOT global but sized as global)

!     ------------------------------------------------------------------

!*jv if ngrsp and lelam then no packing

IF(NGRSP==0.AND.LELAM) RETURN

IF (LMESSP) THEN


!*       1.1 DISTRIBUTE FIELDS
!            -----------------

  ISPN=NPOSSP(MYSETA)
  ISPX=NPOSSP(MYSETA+1)-1
  DO JF=1,KFIELDG
    IASPIO(JF)=MOD(JF-1,NPROC)+1
  ENDDO
  IFIELDS=0
  DO JF=1,KFIELDG
    IF (IASPIO(JF) == MYPROC) THEN
      IFIELDS=IFIELDS+1
    ENDIF
  ENDDO
  IF (LOUTPUT) THEN
    WRITE(NULOUT,*) 'PKSPECA : IFIELDS = ',IFIELDS, ' IASPIO = '
    WRITE(NULOUT,'(15(1X,I4))') IASPIO
  ENDIF

!*       1.2 OPEN A SCRATCH FILE ARPEGE
!            --------------------------

  IF (IFIELDS > 0) THEN
    WRITE(UNIT=CLSCRTCH,FMT='(''SCRATCH.'',I4.4)') MYPROC
    CALL SUPPDATE(0,IDATE)
    CALL NEWFA(1,CNMCA,NSCRTCH,CLSCRTCH,.FALSE.,0,' ',IDATE)
  ENDIF

!*       1.3 PACK DATA THROUGH WRITE AND READ
!            --------------------------------

  ALLOCATE(ZSPECBUF(NSPEC2G))

!*       1.3.1 Send fields I do not pack

  DO JF=1,KFIELDG
    IF (IASPIO(JF) /= MYPROC) THEN
      CALL DIWRSPE(IASPIO(JF),JF,0,0,NSPEC2,PSPEC(1,JF))
    ENDIF
  ENDDO

!*       1.3.2 For my fields : receive, pack and send them back

!*jv packing off/on

  DO JF=1,KFIELDG
    IF (IASPIO(JF) == MYPROC) THEN
      DO JS=ISPN,ISPX
        ZSPECBUF(JS)=PSPEC(JS-ISPN+1,JF)
      ENDDO
      CALL DIWRSPE(IASPIO(JF),JF,1,0,NSPEC2G,ZSPECBUF)
      CALL SPREORD(1,ZSPFILE,ZSPECBUF,.FALSE.)
      CALL FAIENC(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
      CALL FACILE(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
      CALL SPREORD(1,ZSPFILE,ZSPECBUF,.TRUE.)
      CALL DISSPEC(IASPIO(JF),JF,0,0,NSPEC2G,ZSPECBUF,.FALSE.)
      DO JS=ISPN,ISPX
        PSPEC(JS-ISPN+1,JF)=ZSPECBUF(JS)
      ENDDO
    ENDIF
  ENDDO

!*       1.3.3 Receive fields I have not packed

  DO JF=1,KFIELDG
    IF (IASPIO(JF) /= MYPROC) THEN
      CALL DISSPEC(IASPIO(JF),JF,1,0,NSPEC2,PSPEC(1,JF),.FALSE.)
    ENDIF
  ENDDO

  DEALLOCATE(ZSPECBUF)

!*       1.4 CLOSE AND DELETE THE SCRATCH FILE
!            ---------------------------------

  IF (IFIELDS > 0) THEN
    CALL FAIRME(IREP,NSCRTCH,'DELETE')
  ENDIF


ELSE


!*       2.1 OPEN A SCRATCH FILE ARPEGE
!            --------------------------

  WRITE(UNIT=CLSCRTCH,FMT='(''SCRATCH.'',I4.4)') MYPROC
  CALL SUPPDATE(0,IDATE)
  CALL NEWFA(1,CNMCA,NSCRTCH,CLSCRTCH,.FALSE.,0,' ',IDATE)

!*       2.2 PACK DATA THROUGH WRITE AND READ
  !           --------------------------------

  DO JF=1,KFIELDG
    CALL SPREORD(1,ZSPFILE,PSPEC(1,JF),.FALSE.)
    CALL FAIENC(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
    CALL FACILE(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
    CALL SPREORD(1,ZSPFILE,PSPEC(1,JF),.TRUE.)
  ENDDO

!*       2.3 CLOSE AND DELETE THE SCRATCH FILE
!            ---------------------------------

  CALL FAIRME(IREP,NSCRTCH,'DELETE')

ENDIF


RETURN
END SUBROUTINE PKSPECA
