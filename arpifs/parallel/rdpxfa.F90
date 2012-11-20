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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMMP    , ONLY : MYPROC   ,NSTRIN
USE YOMDIM   , ONLY : NDLON    ,NDGLG
USE YOMCT1   , ONLY : LRFILAF
USE YOMCT0   , ONLY : NPROC    ,NFPOS
USE DISGRID_MOD, ONLY : DISGRID_SEND, DISGRID_RECV
USE YOMFPD   , ONLY : NCPLSIZE, NBITEXP, NBITMANT
USE YOMFPIOS , ONLY : NFPXFLD
USE MPL_MODULE , ONLY : MPL_BARRIER

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELDS(NGPTOT,KFIELDS) 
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
REAL(KIND=JPRB) :: ZBUF(NGPTOTG)
INTEGER(KIND=JPIM) :: II,IJ,IPACK
INTEGER(KIND=JPIM) :: ILPRFU, ILSUFU, ILNOMU,IRANG,IB1PAR(20),IPOSEX
INTEGER (KIND=8), ALLOCATABLE :: IVALCO(:)
CHARACTER(LEN=16) :: CLNOMA

INTEGER(KIND=JPIM) :: IDEB, IFIN, IINDEX, IREP, IUNTIN, ILONGA
LOGICAL :: LLREADCOMPACT
REAL(KIND=JPRB) :: ZCHMID(4),Z1,Z2,Z3,Z4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "uncompact.h"
END INTERFACE

!     ------------------------------------------------------------------

#include "sumpioh.intfb.h"
#include "openfa.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDPXFA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    OPEN AND CHECK FILE.
!           --------------------

IF (KFIELDS > 0) THEN

IF (MYPROC <= NSTRIN) THEN
  CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)

  !check weather this is a compressed frame file or not
  CALL LFILEC (IREP,IUNTIN,'CADRE-FRANKSCHMI',ZCHMID,4)
  IF (ZCHMID(1)==-2.0_JPRB) THEN
     LLREADCOMPACT=.TRUE.
  ELSE
     LLREADCOMPACT=.FALSE.
  ENDIF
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
        CALL FANUMU (IUNTIN,IRANG)
        CALL FANFAR (IREP,IRANG,CDPREF(IFLDA),KLEV(IFLDA),CDSUFF(IFLDA),CLNOMA,IB1PAR(6),&
         &         ILPRFU,ILSUFU,ILNOMU)
        CALL LFINFO (IREP,IUNTIN,CLNOMA(1:ILNOMU),ILONGA,IPOSEX)
        IF (.NOT. ALLOCATED(IVALCO))     ALLOCATE (IVALCO (ILONGA))
        CALL LFILEC (IREP,IUNTIN,CLNOMA(1:ILNOMU),IVALCO,ILONGA)
        ILONGA=ILONGA-2
        !attention le premier elelent sorti de lfilec n'est pas informatif (par ce que le
        !champs a C)tC) C)critC) par facile et rajoute une information en dC)but 
        CALL UNCOMPACT(ZBUF,NGPTOTG,NBITEXP,NBITMANT,IVALCO(2:ILONGA))
        IPACK=0
        ZREALG(:,JFIELD)=0.
        DO IJ=1,NDGLG
          DO II=1,NDLON
            IF ((IJ<=NCPLSIZE).OR.(IJ>=NDGLG-NCPLSIZE).OR.(II<=NCPLSIZE).OR.&
              &(II>=NDLON-NCPLSIZE)) THEN
              IPACK=IPACK+1
              ZREALG((IJ-1)*NDLON+II,JFIELD)=ZBUF(IPACK)
            ENDIF
          ENDDO
        ENDDO
        DO IJ=NCPLSIZE+1,NDGLG-NCPLSIZE-1
          DO II=NCPLSIZE+1,NDLON-NCPLSIZE-1
            Z1=1.0/(IJ-NCPLSIZE)
            Z2=1.0/(NDGLG-NCPLSIZE-IJ)
            Z3=1.0/(II-NCPLSIZE)
            Z4=1.0/(NDLON-NCPLSIZE-II)
            ZREALG((IJ-1)*NDLON+II,JFIELD)=(Z1*ZREALG((NCPLSIZE-1)*NDLON+II,JFIELD)&
             &+Z2*ZREALG((NDGLG-NCPLSIZE-1)*NDLON+II,JFIELD)&
             &+Z3*ZREALG((IJ-1)*NDLON+NCPLSIZE,JFIELD)&
             &+Z4*ZREALG((IJ-1)*NDLON+NDLON-NCPLSIZE,JFIELD))&
             &/(Z1+Z2+Z3+Z4) 
          ENDDO
        ENDDO
      ELSE
        CALL FACILE(IREP,IUNTIN,CDPREF(IFLDA),KLEV(IFLDA),CDSUFF(IFLDA),&
         & ZREALG(:,JFIELD),.FALSE.)  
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
END SUBROUTINE RDPXFA
