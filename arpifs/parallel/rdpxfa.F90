SUBROUTINE RDPXFA(PFIELDS,CDPREF,KLEV,CDSUFF,KFIELDS,KFILE)

!**** *RDPXFA*  - Read pre-processed fields from intermediate file PX... (Fullpos)
!                     Part of DM counterpart of SPECFITASM.

!     Purpose.
!     --------
!        To Read and distribute the horizontally pre-processed gridpoint fields 
!        that should be modified : after fit of orography or before being read by 
!        SUSPECADM (fit).
!        File will be closed at end of WRFPPX.

!**   Interface.
!     ----------
!        *CALL* *RDPXFA*

!        Explicit arguments :
!        --------------------

!            PFIELDS : gridpoint fields buffer
!            CDPREF  : prefix of field names to read
!            KLEV    : level  of field names to read
!            CDSUFF  : suffix of field names to read
!            KFIELDS : number of fields in buffer
!            KFILE   : identificator of the file to use

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation
!        Remark : while reading, the field may contain the poles ; 
!        the usual length of a pole row is NLOENG(1), but NDLON is a 
!        safer majorant. 

!     Externals.
!     ----------
!           OPENFA
!        Processor communication routines
!           DISGRID
!        DM environment setup routine

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 97-12-29

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Apr 2008  K. Yessad: use DISGRID instead of DISGRID_C + cleanings
!      R. El Khatib : 23-04-2010 use disgrid_mod
!      P. Marguinaud: 18-06-2012 use facile_compact & faget_compact
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMGEM   , ONLY : YRGEM
USE YOMMP0   , ONLY : NPROC, MYPROC, NSTRIN
USE YOMCT0   , ONLY : NFPOS
USE YOMCT1   , ONLY : LRFILAF
USE DISGRID_MOD, ONLY : DISGRID_SEND, DISGRID_RECV
USE YOMFPIOS , ONLY : NFPXFLD
USE MPL_MODULE,ONLY : MPL_BARRIER

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELDS(YRGEM%NGPTOT,KFIELDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPREF(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KFIELDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDSUFF(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 

!     ------------------------------------------------------------------

!     INFD     : number of fields in the current chunk for each processor
!     IFLDOFF  : fields offset after distribution among procs in charge of biperiodicisation.
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)
INTEGER(KIND=JPIM) :: IBFA, ICHUNKS, IEFA, IBFAL, IEFAL
INTEGER(KIND=JPIM) :: IFLDA, IFLDSCH, INFG, INFL, JCH, JFIELD, JROC

INTEGER(KIND=JPIM) :: IDATEF(11)
REAL(KIND=JPRB), ALLOCATABLE :: ZREALG(:,:)

INTEGER(KIND=JPIM) :: IDEB, IFIN, IINDEX, IREP, IUNTIN
LOGICAL :: LLREADCOMPACT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sumpioh.intfb.h"
#include "openfa.intfb.h"
#include "facile_compact.intfb.h" 
#include "faget_compact.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('RDPXFA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    OPEN AND CHECK FILE.
!           --------------------

IF (KFIELDS > 0) THEN

IF (MYPROC <= NSTRIN) THEN
  CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)

!check whether this is a compressed frame file or not
  CALL FAGET_COMPACT (IREP, IUNTIN, LLREADCOMPACT)

ENDIF

!*    2.    PREPARATIONS
!           ------------

!     Maximum size of fields chunks :
IF (NFPOS == 0) THEN
! nfpxfld has not been initialized
  IFLDSCH=KFIELDS
ELSEIF (NFPXFLD <= 0) THEN
  IFLDSCH=KFIELDS
ELSE
  IFLDSCH=NFPXFLD
ENDIF
ICHUNKS=(KFIELDS-1)/IFLDSCH+1

DO JCH=1,ICHUNKS

!*       2.1 SETUP DISTRIBUTION AMONG PROCESSOR

  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,KFIELDS)
  INFG=IEFA-IBFA+1
  CALL SUMPIOH(NPROC,NSTRIN,INFG,INFD,IFLDOFF)
  INFL=INFD(MYPROC)

!*       2.2 ALLOCATE FIELD-DISTRIBUTED ARRAYS

  ALLOCATE(ZREALG(NGPTOTG,INFL))

!     3.    READ & SEND FIELDS
!           ------------------

  IF (INFL > 0) THEN

    IBFAL=IBFA+IFLDOFF(MYPROC)
    IEFAL=IBFA-1+IFLDOFF(MYPROC)+INFL

    DO JFIELD=1,INFL
      IFLDA=IBFAL-1+JFIELD
      IF (LLREADCOMPACT) THEN
        CALL FACILE_COMPACT &
       &   (IREP, IUNTIN, CDPREF (IFLDA), KLEV (IFLDA), CDSUFF (IFLDA), ZREALG (:,JFIELD), .FALSE.)
      ELSE
        CALL FACILE         &
       &   (IREP, IUNTIN, CDPREF (IFLDA), KLEV (IFLDA), CDSUFF (IFLDA), ZREALG (:,JFIELD), .FALSE.)  
      ENDIF

    ENDDO

    CALL DISGRID_SEND(INFL,ZREALG,JCH,PFIELDS(:,IBFAL:IEFAL))

  ENDIF

!     4.    RECIEVE FIELDS
!           --------------

  DO JROC=1,NPROC
    IF (INFD(JROC) > 0) THEN
      IBFAL=IBFA+IFLDOFF(JROC)
      IEFAL=IBFA-1+IFLDOFF(JROC)+INFD(JROC)
      IF (JROC /= MYPROC) THEN
        CALL DISGRID_RECV(JROC,INFD(JROC),PFIELDS(:,IBFAL:IEFAL),JCH)
      ENDIF  
    ENDIF  
  ENDDO

  DEALLOCATE(ZREALG)

  CALL MPL_BARRIER(CDSTRING='RDPXFA:')

ENDDO

!*    5.    CLOSE FILE
!           ----------

IF (MYPROC <= NSTRIN) THEN
  IF (LRFILAF) THEN
    CALL LFILAF(IREP,IUNTIN,.FALSE.)
  ENDIF
  CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
ENDIF

ENDIF ! KFIELDS > 0
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDPXFA',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE RDPXFA
